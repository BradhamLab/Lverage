"""Tests for per-species BLAST database building and caching (issue #34).

datasets, makeblastdb, blastdbcmd and blastp are mocked throughout; the one
real-tool test at the end is opt-in and skipped unless explicitly enabled.
"""

import io
import json
import os
import shutil
import stat
import subprocess
import tempfile
import threading
import time
import unittest
import zipfile
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from lverage import blast_db
from lverage.blast import DEFAULT_MAX_TARGET_SEQS, LocalBlastSearcher
from lverage.cli import METADATA_SCHEMA_VERSION, build_parser, main
from lverage.evidence import EvidenceCollector


PROTEOME = (
    ">NP_000001.1 homeobox protein A [Homo sapiens]\nMPEPTIDE\n"
    ">NP_000002.1 superoxide dismutase [Cu-Zn] [Homo sapiens]\nMKVLAAGIV\n"
)


class FakeTools:
    """Stand-in for datasets, makeblastdb and blastdbcmd."""

    def __init__(self, proteome=PROTEOME, accession="GCF_000001405.40",
                 download_error=None, makeblastdb_error=None, include_protein=True,
                 download_delay=0.0):
        self.proteome = proteome
        self.accession = accession
        self.download_error = download_error
        self.makeblastdb_error = makeblastdb_error
        self.include_protein = include_protein
        self.download_delay = download_delay
        self.calls = []
        self.downloads = []
        self.lock = threading.Lock()

    def which(self, name):
        return f"/fake/{Path(name).name}"

    def run(self, command, **kwargs):
        with self.lock:
            self.calls.append(list(command))
        tool = Path(command[0]).name
        if tool == "datasets":
            if "--version" in command:
                return SimpleNamespace(stdout="datasets version: 16.0.0\n", stderr="")
            return self._download(command)
        if tool == "makeblastdb":
            if "-version" in command:
                return SimpleNamespace(stdout="makeblastdb: 2.15.0+\n Package: blast 2.15.0\n", stderr="")
            if self.makeblastdb_error is not None:
                raise self.makeblastdb_error
            out = command[command.index("-out") + 1]
            for suffix in ("pin", "phr", "psq"):
                Path(f"{out}.{suffix}").write_bytes(b"db")
            return SimpleNamespace(stdout="", stderr="")
        if tool == "blastdbcmd":
            if "-info" in command:
                return SimpleNamespace(stdout="Database: x\n\t2 sequences; 17 total residues\n", stderr="")
            return SimpleNamespace(stdout=command[command.index("-entry") + 1] + "\n", stderr="")
        raise AssertionError(f"unexpected command {command}")

    def _download(self, command):
        tax_id = command[command.index("taxon") + 1]
        start = time.monotonic()
        if self.download_delay:
            time.sleep(self.download_delay)
        if self.download_error is not None:
            raise self.download_error
        destination = command[command.index("--filename") + 1]
        with zipfile.ZipFile(destination, "w") as archive:
            archive.writestr(
                "ncbi_dataset/data/assembly_data_report.jsonl",
                json.dumps({"accession": self.accession,
                            "organism": {"organismName": "Homo sapiens", "taxId": int(tax_id)}}) + "\n",
            )
            if self.include_protein:
                archive.writestr(f"ncbi_dataset/data/{self.accession}/protein.faa", self.proteome)
        with self.lock:
            self.downloads.append((tax_id, start, time.monotonic()))
        return SimpleNamespace(stdout="", stderr="")


class CacheTestCase(unittest.TestCase):

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.cache = self.root / "cache"
        self.tools = FakeTools()
        self.patch_tools(self.tools)

    def patch_tools(self, tools):
        for patcher in getattr(self, "_patchers", []):
            patcher.stop()
        self._patchers = [
            patch("lverage.blast_db.shutil.which", side_effect=tools.which),
            patch("lverage.blast_db.subprocess.run", side_effect=tools.run),
        ]
        for patcher in self._patchers:
            patcher.start()
            self.addCleanup(patcher.stop)
        self.tools = tools


class CacheLocationTests(unittest.TestCase):

    def test_flag_beats_env_beats_xdg_beats_platform(self):
        env = {"LVERAGE_CACHE_DIR": "/env/cache", "XDG_CACHE_HOME": "/xdg"}
        resolve = blast_db.resolve_cache_dir
        self.assertEqual(resolve("/flag/cache", environ=env, platform="linux", home="/home/u"),
                         Path("/flag/cache"))
        self.assertEqual(resolve(None, environ=env, platform="linux", home="/home/u"),
                         Path("/env/cache"))
        self.assertEqual(resolve(None, environ={"XDG_CACHE_HOME": "/xdg"}, platform="darwin",
                                 home="/Users/u"), Path("/xdg/lverage"))
        self.assertEqual(resolve(None, environ={}, platform="darwin", home="/Users/u"),
                         Path("/Users/u/Library/Caches/lverage"))
        self.assertEqual(resolve(None, environ={}, platform="linux", home="/home/u"),
                         Path("/home/u/.cache/lverage"))
        self.assertEqual(resolve(None, environ={"LOCALAPPDATA": "/appdata"}, platform="win32",
                                 home="/home/u"), Path("/appdata/lverage/Cache"))
        self.assertEqual(resolve(None, environ={}, platform="win32", home="/home/u"),
                         Path("/home/u/AppData/Local/lverage/Cache"))

    def test_empty_and_relative_values_are_ignored(self):
        resolve = blast_db.resolve_cache_dir
        env = {"LVERAGE_CACHE_DIR": "  ", "XDG_CACHE_HOME": "relative/xdg"}
        self.assertEqual(resolve("", environ=env, platform="linux", home="/home/u"),
                         Path("/home/u/.cache/lverage"))

    def test_relative_home_never_falls_back_to_current_directory(self):
        with self.assertRaises(blast_db.BlastDatabaseError):
            blast_db.resolve_cache_dir(None, environ={}, platform="linux", home="relative")

    def test_layout_is_versioned(self):
        self.assertEqual(blast_db.species_database_dir("/c", 9606),
                         Path("/c/blast/v1/refseq-reference/9606"))


class ValidationTests(unittest.TestCase):
    """Every invalid input raises ValueError naming the parameter and the value."""

    def assert_rejected(self, call, name, value):
        with self.assertRaises(ValueError) as raised:
            call()
        message = str(raised.exception)
        self.assertIn(name, message)
        self.assertIn(repr(value), message)

    def test_invalid_tax_ids(self):
        for bad in (0, -5, True, False, 1.0, float("nan"), "9606", None):
            with self.subTest(value=bad):
                self.assert_rejected(lambda: blast_db.species_database_dir("/c", bad), "tax_id", bad)
                self.assert_rejected(lambda: blast_db.build_species_database(bad, "/c"), "tax_id", bad)
                self.assert_rejected(lambda: blast_db.ensure_species_databases([9606, bad], "/c"),
                                     "tax_id", bad)
                self.assert_rejected(lambda: blast_db.pending_tax_ids([bad], "/c"), "tax_id", bad)

    def test_invalid_cache_dirs(self):
        for bad in ("", "   ", None, 5, True):
            with self.subTest(value=bad):
                self.assert_rejected(lambda: blast_db.species_database_dir(bad, 9606), "cache_dir", bad)
                self.assert_rejected(lambda: blast_db.build_species_database(9606, bad), "cache_dir", bad)
                self.assert_rejected(lambda: blast_db.ensure_species_databases([9606], bad),
                                     "cache_dir", bad)

    def test_invalid_refresh_and_executables(self):
        for bad in (1, 0, "yes", None):
            with self.subTest(refresh=bad):
                self.assert_rejected(
                    lambda: blast_db.build_species_database(9606, "/c", refresh=bad), "refresh", bad)
                self.assert_rejected(
                    lambda: blast_db.ensure_species_databases([9606], "/c", refresh=bad), "refresh", bad)
        for name in ("datasets", "makeblastdb", "blastdbcmd"):
            for bad in ("", "  ", None):
                with self.subTest(name=name, value=bad):
                    self.assert_rejected(
                        lambda: blast_db.build_species_database(9606, "/c", **{name: bad}), name, bad)

    def test_validation_happens_before_anything_is_written(self):
        with tempfile.TemporaryDirectory() as root:
            cache = Path(root) / "cache"
            with self.assertRaises(ValueError):
                blast_db.build_species_database(9606, cache, refresh="yes")
            self.assertFalse(cache.exists())


class BuildTests(CacheTestCase):

    def test_build_writes_database_and_manifest_with_private_dirs(self):
        database = blast_db.build_species_database(9606, self.cache)
        entry = self.cache / "blast" / "v1" / "refseq-reference" / "9606"
        self.assertTrue(database.built)
        self.assertEqual(database.prefix, str(entry / "proteins"))
        self.assertEqual(sorted(p.name for p in entry.iterdir()),
                         ["manifest.json", "proteins.phr", "proteins.pin", "proteins.psq"])
        manifest = json.loads((entry / "manifest.json").read_text())
        self.assertEqual(manifest, database.manifest)
        self.assertEqual(manifest["tax_id"], 9606)
        self.assertEqual(manifest["species_name"], "Homo sapiens")
        self.assertEqual(manifest["assembly_accession"], "GCF_000001405.40")
        self.assertEqual(manifest["protein_count"], 2)
        self.assertEqual(manifest["total_residues"], 17)
        import hashlib
        self.assertEqual(manifest["fasta_sha256"], hashlib.sha256(PROTEOME.encode()).hexdigest())
        self.assertEqual(manifest["datasets_version"], "datasets version: 16.0.0")
        self.assertEqual(manifest["makeblastdb_version"], "makeblastdb: 2.15.0+")
        self.assertIn("built_at", manifest)
        for directory in (self.cache, self.cache / "blast", entry.parent):
            self.assertEqual(stat.S_IMODE(directory.stat().st_mode) & 0o077, 0, directory)
        download = next(c for c in self.tools.calls if "download" in c)
        self.assertEqual(download[:8], ["/fake/datasets", "download", "genome", "taxon", "9606",
                                        "--reference", "--include", "protein"])
        build = next(c for c in self.tools.calls if Path(c[0]).name == "makeblastdb" and "-in" in c)
        self.assertIn("-parse_seqids", build)
        self.assertEqual(build[build.index("-dbtype") + 1], "prot")
        retrieval = next(c for c in self.tools.calls if "-entry" in c)
        self.assertEqual(retrieval[retrieval.index("-entry") + 1], "NP_000001.1")
        self.assertEqual(list((entry.parent / ".tmp").iterdir()), [])

    def test_manifest_round_trip(self):
        database = blast_db.build_species_database(9606, self.cache)
        entry = Path(database.prefix).parent
        before = blast_db.read_manifest(entry, 9606)
        blast_db.write_manifest(entry, before)
        self.assertEqual(blast_db.read_manifest(entry, 9606), before)
        self.assertEqual(blast_db.find_cached_database(self.cache, 9606).manifest, before)

    def test_cached_entry_is_reused_without_tools(self):
        blast_db.build_species_database(9606, self.cache)
        self.patch_tools(SimpleNamespace(which=lambda name: None,
                                         run=lambda *a, **k: self.fail("ran a tool")))
        database = blast_db.build_species_database(9606, self.cache)
        self.assertFalse(database.built)

    def test_invalid_or_partial_entries_are_rebuilt(self):
        entry = blast_db.species_database_dir(self.cache, 9606)
        corruptions = {
            "missing manifest": lambda: (entry / "manifest.json").unlink(),
            "bad json": lambda: (entry / "manifest.json").write_text("{not json"),
            "wrong tax id": lambda: self._edit_manifest(entry, tax_id=10090),
            "bad sha": lambda: self._edit_manifest(entry, fasta_sha256="abc"),
            "missing field": lambda: self._edit_manifest(entry, species_name=None),
            "older manifest version": lambda: self._edit_manifest(entry, manifest_version=0),
            "zero proteins": lambda: self._edit_manifest(entry, protein_count=0),
            "missing index": lambda: (entry / "proteins.pin").unlink(),
        }
        for label, corrupt in corruptions.items():
            with self.subTest(label):
                blast_db.build_species_database(9606, self.cache)
                corrupt()
                self.assertIsNone(blast_db.find_cached_database(self.cache, 9606))
                database = blast_db.build_species_database(9606, self.cache)
                self.assertTrue(database.built)
                self.assertIsNotNone(blast_db.find_cached_database(self.cache, 9606))

    def _edit_manifest(self, entry, **changes):
        manifest = json.loads((entry / "manifest.json").read_text())
        manifest.update(changes)
        (entry / "manifest.json").write_text(json.dumps(manifest))

    def test_pending_tax_ids_lists_missing_and_invalid_entries(self):
        self.assertEqual(blast_db.pending_tax_ids([9606, 10090], self.cache), [9606, 10090])
        blast_db.build_species_database(9606, self.cache)
        self.assertEqual(blast_db.pending_tax_ids([9606, 10090], self.cache), [10090])
        self.assertEqual(blast_db.pending_tax_ids([9606, 10090], self.cache, refresh=True),
                         [9606, 10090])
        self._edit_manifest(blast_db.species_database_dir(self.cache, 9606), manifest_version=0)
        self.assertEqual(blast_db.pending_tax_ids([9606], self.cache), [9606])

    def test_valid_entries_never_expire(self):
        blast_db.build_species_database(9606, self.cache)
        self._edit_manifest(blast_db.species_database_dir(self.cache, 9606),
                            built_at="2000-01-01T00:00:00+00:00")
        downloads = len(self.tools.downloads)
        self.assertFalse(blast_db.build_species_database(9606, self.cache).built)
        self.assertEqual(len(self.tools.downloads), downloads)

    def test_refresh_rebuilds_valid_entry(self):
        first = blast_db.build_species_database(9606, self.cache)
        downloads = len(self.tools.downloads)
        again = blast_db.build_species_database(9606, self.cache)
        self.assertFalse(again.built)
        self.assertEqual(len(self.tools.downloads), downloads)
        refreshed = blast_db.build_species_database(9606, self.cache, refresh=True)
        self.assertTrue(refreshed.built)
        self.assertEqual(len(self.tools.downloads), downloads + 1)
        self.assertEqual(refreshed.prefix, first.prefix)
        tmp = Path(first.prefix).parent.parent / ".tmp"
        self.assertEqual(list(tmp.iterdir()), [])

    def test_crash_during_build_leaves_nothing_that_looks_valid(self):
        self.tools.makeblastdb_error = KeyboardInterrupt()
        with self.assertRaises(KeyboardInterrupt):
            blast_db.build_species_database(9606, self.cache)
        entry = blast_db.species_database_dir(self.cache, 9606)
        self.assertFalse(entry.exists())
        self.assertEqual(list((entry.parent / ".tmp").iterdir()), [])
        self.assertIsNone(blast_db.find_cached_database(self.cache, 9606))

    def test_crash_during_refresh_keeps_previous_entry(self):
        blast_db.build_species_database(9606, self.cache)
        self.tools.makeblastdb_error = subprocess.CalledProcessError(1, "makeblastdb", stderr="disk full")
        with self.assertRaisesRegex(blast_db.BuildError, "disk full"):
            blast_db.build_species_database(9606, self.cache, refresh=True)
        self.assertIsNotNone(blast_db.find_cached_database(self.cache, 9606))

    def test_stale_temporary_build_from_killed_process_is_ignored_and_cleaned(self):
        scratch = self.cache / "blast" / "v1" / "refseq-reference" / ".tmp"
        scratch.mkdir(parents=True)
        stale = scratch / "9606-build-dead"
        stale.mkdir()
        (stale / "proteins.pin").write_bytes(b"half")
        self.assertIsNone(blast_db.find_cached_database(self.cache, 9606))
        blast_db.build_species_database(9606, self.cache)
        self.assertFalse(stale.exists())

    def test_lock_serializes_parallel_builders(self):
        self.tools.download_delay = 0.2
        results = []
        errors = []

        def build():
            try:
                results.append(blast_db.build_species_database(9606, self.cache))
            except Exception as error:  # pragma: no cover - surfaced below
                errors.append(error)

        threads = [threading.Thread(target=build) for _ in range(2)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
        self.assertEqual(errors, [])
        self.assertEqual(len(self.tools.downloads), 1)
        self.assertEqual(sorted(result.built for result in results), [False, True])

    def test_lock_serializes_parallel_refreshes(self):
        blast_db.build_species_database(9606, self.cache)
        self.tools.downloads.clear()
        self.tools.download_delay = 0.15
        threads = [threading.Thread(target=blast_db.build_species_database,
                                    args=(9606, self.cache), kwargs={"refresh": True})
                   for _ in range(2)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
        (_, start_a, end_a), (_, start_b, end_b) = sorted(self.tools.downloads, key=lambda d: d[1])
        self.assertGreaterEqual(start_b, end_a)
        self.assertIsNotNone(blast_db.find_cached_database(self.cache, 9606))


class BuildErrorTests(CacheTestCase):

    def assert_build_error(self, error_type, pattern):
        with self.assertRaisesRegex(error_type, pattern):
            blast_db.build_species_database(9606, self.cache)
        self.assertIsNone(blast_db.find_cached_database(self.cache, 9606))
        tmp = self.cache / "blast" / "v1" / "refseq-reference" / ".tmp"
        self.assertEqual(list(tmp.iterdir()) if tmp.exists() else [], [])

    def test_missing_tool(self):
        self.patch_tools(SimpleNamespace(
            which=lambda name: None if name == "datasets" else f"/fake/{name}",
            run=self.tools.run))
        self.assert_build_error(blast_db.ToolNotFoundError, r"datasets")

    def test_missing_tools_are_all_named(self):
        self.patch_tools(SimpleNamespace(which=lambda name: None, run=self.tools.run))
        with self.assertRaises(blast_db.ToolNotFoundError) as raised:
            blast_db.build_species_database(9606, self.cache)
        for tool in ("datasets", "makeblastdb", "blastdbcmd"):
            self.assertIn(tool, str(raised.exception))

    def test_missing_makeblastdb(self):
        self.patch_tools(SimpleNamespace(
            which=lambda name: None if name == "makeblastdb" else f"/fake/{name}",
            run=self.tools.run))
        self.assert_build_error(blast_db.ToolNotFoundError, r"makeblastdb")

    def test_makeblastdb_failure(self):
        self.tools.makeblastdb_error = subprocess.CalledProcessError(
            1, "makeblastdb", stderr="BLAST Database creation error: bad input")
        self.assert_build_error(blast_db.BuildError, "makeblastdb failed.*bad input")

    def test_makeblastdb_vanishing_after_lookup_is_reported_per_tax_id(self):
        self.tools.makeblastdb_error = FileNotFoundError(2, "No such file", "/fake/makeblastdb")
        databases, failures = blast_db.ensure_species_databases([9606], self.cache)
        self.assertEqual(databases, {})
        self.assertIsInstance(failures[9606], blast_db.BlastDatabaseError)
        self.assertIn("9606", str(failures[9606]))
        self.assertIsNone(blast_db.find_cached_database(self.cache, 9606))

    def test_retrieval_check_failure(self):
        original = self.tools.run

        def run(command, **kwargs):
            if Path(command[0]).name == "blastdbcmd" and "-entry" in command:
                raise subprocess.CalledProcessError(1, "blastdbcmd", stderr="OID not found")
            return original(command, **kwargs)

        self.patch_tools(SimpleNamespace(which=self.tools.which, run=run))
        self.assert_build_error(blast_db.BuildError, "could not retrieve.*OID not found")

    def test_failed_download(self):
        self.tools.download_error = subprocess.CalledProcessError(
            1, "datasets", stderr="Error: dial tcp: lookup api.ncbi.nlm.nih.gov: no such host")
        self.assert_build_error(blast_db.DownloadError, "no such host")

    def test_no_reference_genome_message_from_datasets(self):
        self.tools.download_error = subprocess.CalledProcessError(
            1, "datasets", stderr="Error: No assemblies found that match selection")
        self.assert_build_error(blast_db.NoReferenceGenomeError, "no reference genome")

    def test_genbank_only_reference_is_not_refseq(self):
        self.tools.accession = "GCA_000002035.4"
        self.assert_build_error(blast_db.NoReferenceGenomeError, "no RefSeq reference genome")

    def test_no_protein_annotation(self):
        self.tools.include_protein = False
        self.assert_build_error(blast_db.NoProteinAnnotationError, "no protein annotation")

    def test_duplicate_identifiers(self):
        self.tools.proteome = PROTEOME + ">NP_000001.1 again [Homo sapiens]\nMK\n"
        self.assert_build_error(blast_db.BuildError, "duplicate record identifiers")

    def test_ensure_collects_failures_per_tax_id(self):
        blast_db.build_species_database(9606, self.cache)
        self.tools.download_error = subprocess.CalledProcessError(1, "datasets", stderr="offline")
        databases, failures = blast_db.ensure_species_databases([9606, 10090], self.cache)
        self.assertEqual(list(databases), [9606])
        self.assertEqual(list(failures), [10090])
        self.assertIsInstance(failures[10090], blast_db.DownloadError)


def species_info(residues):
    return SimpleNamespace(stdout=f"Database: x\n\t10 sequences; {residues:,} total residues\n")


def hit(accession, description, evalue=1e-30):
    return SimpleNamespace(
        accession=accession, hit_def=description, hit_id=f"ref|{accession}|",
        hsps=[SimpleNamespace(expect=evalue, bits=100.0, identities=80, align_length=100,
                              query_start=1, query_end=5)],
    )


class PerSpeciesSearchTests(unittest.TestCase):

    def setUp(self):
        which = patch("lverage.blast.shutil.which", side_effect=lambda path: f"/resolved/{path}")
        which.start()
        self.addCleanup(which.stop)
        self.species = {"Homo sapiens": 9606, "Mus musculus": 10090}
        self.databases = {9606: "/cache/9606/proteins", 10090: "/cache/10090/proteins"}
        # Header brackets deliberately disagree with the database species.
        self.results = {
            "/cache/9606/proteins": [hit("NP_H1", "protein [Mus musculus]", 1e-40),
                                     hit("NP_H2", "hypothetical protein [Homo sapiens]")],
            "/cache/10090/proteins": [hit("NP_M1", "protein without brackets", 1e-20)],
        }
        self.calls = []

        def run(command, **kwargs):
            self.calls.append(command)
            db = command[command.index("-db") + 1]
            if "-info" in command:
                return species_info({"/cache/9606/proteins": 1_000_000,
                                     "/cache/10090/proteins": 250_000}[db])
            if command[0].endswith("blastp"):
                return SimpleNamespace(stdout=db)
            entry = command[command.index("-entry") + 1]
            return SimpleNamespace(stdout=f"SEQ-{entry}-{Path(db).parent.name}")

        run_patch = patch("lverage.blast.subprocess.run", side_effect=run)
        run_patch.start()
        self.addCleanup(run_patch.stop)
        parse_patch = patch(
            "lverage.blast.NCBIXML.parse",
            side_effect=lambda handle: iter([SimpleNamespace(alignments=self.results[handle.getvalue()])]),
        )
        parse_patch.start()
        self.addCleanup(parse_patch.stop)

    def make(self, **kwargs):
        return LocalBlastSearcher(species_map=self.species, species_databases=self.databases, **kwargs)

    def test_runs_blastp_once_per_species_with_shared_dbsize(self):
        searcher = self.make(top_n=3)
        self.assertEqual(searcher.dbsize, 1_250_000)
        self.assertEqual(searcher.mode, "per-species")
        self.calls.clear()
        searcher.get_orthologs("QUERY")
        blastp = [c for c in self.calls if c[0].endswith("blastp")]
        self.assertEqual([c[c.index("-db") + 1] for c in blastp],
                         ["/cache/9606/proteins", "/cache/10090/proteins"])
        for command in blastp:
            self.assertEqual(command[command.index("-dbsize") + 1], "1250000")
            # One species per run: max(top_n, 500).
            self.assertEqual(command[command.index("-max_target_seqs") + 1],
                             str(DEFAULT_MAX_TARGET_SEQS))

    def test_per_species_depth_scales_with_large_top_n(self):
        self.assertEqual(self.make(top_n=800).max_target_seqs, 800)

    def test_max_target_seqs_override_applies_to_every_run(self):
        searcher = self.make(top_n=3, max_target_seqs=42)
        self.calls.clear()
        searcher.get_orthologs("QUERY")
        blastp = [c for c in self.calls if c[0].endswith("blastp")]
        self.assertEqual(len(blastp), 2)
        for command in blastp:
            self.assertEqual(command[command.index("-max_target_seqs") + 1], "42")

    def test_species_come_from_the_database_not_the_header(self):
        evidence_events = []
        collector = EvidenceCollector(callback=evidence_events.append)
        records = self.make().get_orthologs("QUERY", evidence_collector=collector)
        self.assertEqual([(r.accession, r.species_name, r.species_tax_id) for r in records], [
            ("NP_H1", "Homo sapiens", 9606), ("NP_M1", "Mus musculus", 10090),
        ])
        search = next(e for e in evidence_events if e["event"] == "blast_search")
        # The #35 blast_search event, plus only database_mode.
        self.assertEqual(search["database_mode"], "per-species")
        self.assertEqual(search["hit_count"], 3)
        self.assertEqual(search["retained_hit_count"], 2)
        self.assertEqual(search["top_n_per_species"], 20)
        self.assertNotIn("dbsize", search)
        self.assertNotIn("species_hit_counts", search)

    def test_each_sequence_is_retrieved_from_its_own_database(self):
        records = self.make().get_orthologs("QUERY")
        self.assertEqual([r.sequence for r in records],
                         ["SEQ-ref|NP_H1|-9606", "SEQ-ref|NP_M1|-10090"])
        retrievals = [c for c in self.calls if "-entry" in c]
        self.assertEqual([(c[c.index("-entry") + 1], c[c.index("-db") + 1]) for c in retrievals], [
            ("ref|NP_H1|", "/cache/9606/proteins"), ("ref|NP_M1|", "/cache/10090/proteins"),
        ])

    def test_top_n_is_exact_per_species_database(self):
        # Human hits are all far stronger than the single mouse hit; with one
        # database per species the mouse hit still reaches the per-species cut.
        self.results["/cache/9606/proteins"] = [
            hit(f"NP_H{i}", "protein", 10.0 ** -(90 - i)) for i in range(5)]
        records = self.make(top_n=2).get_orthologs("QUERY")
        self.assertEqual([r.accession for r in records], ["NP_H0", "NP_H1", "NP_M1"])

    def test_species_without_hits_are_searched_and_contribute_nothing(self):
        self.results["/cache/10090/proteins"] = []
        records = self.make().get_orthologs("QUERY")
        self.assertEqual([r.species_tax_id for r in records], [9606])
        self.assertEqual(len([c for c in self.calls if c[0].endswith("blastp")]), 2)

    def _fail_blastp_for(self, *databases):
        import lverage.blast as blast_module
        run_before = blast_module.subprocess.run.side_effect

        def failing(command, **kwargs):
            if command[0].endswith("blastp") and any(db in command for db in databases):
                raise subprocess.CalledProcessError(2, command, stderr="BLAST engine error")
            return run_before(command, **kwargs)

        blast_module.subprocess.run.side_effect = failing

    def test_blastp_failure_for_one_species_is_recorded_and_others_searched(self):
        # Decision for #21: one species' blastp failure no longer ends the gene.
        searcher = self.make()
        self._fail_blastp_for("/cache/10090/proteins")
        events = []
        records = searcher.get_orthologs(
            "QUERY", evidence_collector=EvidenceCollector(callback=events.append))
        self.assertEqual([(r.accession, r.species_tax_id) for r in records], [("NP_H1", 9606)])
        self.assertEqual(len(searcher.last_failures), 1)
        failure = searcher.last_failures[0]
        self.assertEqual((failure["stage_name"], failure["item"]), ("blast", "species-search"))
        self.assertEqual((failure["species_name"], failure["species_tax_id"]), ("Mus musculus", 10090))
        self.assertIn("BLAST engine error", failure["error"])
        stage_failures = [e for e in events if e["event"] == "stage_failure"]
        self.assertEqual(len(stage_failures), 1)
        self.assertEqual(stage_failures[0]["species_tax_id"], 10090)
        search = next(e for e in events if e["event"] == "blast_search")
        self.assertEqual(search["retained_hit_count"], 1)

    def test_blastp_failure_for_every_species_still_raises(self):
        searcher = self.make()
        self._fail_blastp_for("/cache/9606/proteins", "/cache/10090/proteins")
        with self.assertRaises(subprocess.CalledProcessError):
            searcher.get_orthologs("QUERY")
        self.assertEqual(len(searcher.last_failures), 2)

    def test_combined_database_blastp_failure_still_raises(self):
        combined = LocalBlastSearcher("/cache/9606/proteins", self.species)
        self._fail_blastp_for("/cache/9606/proteins")
        with self.assertRaises(subprocess.CalledProcessError):
            combined.get_orthologs("QUERY")

    def test_unparsable_output_for_one_species_is_recorded(self):
        searcher = self.make()
        import lverage.blast as blast_module
        parse_before = blast_module.NCBIXML.parse.side_effect

        def parse(handle):
            if handle.getvalue() == "/cache/10090/proteins":
                return iter([])
            return parse_before(handle)

        blast_module.NCBIXML.parse.side_effect = parse
        records = searcher.get_orthologs("QUERY")
        self.assertEqual([r.species_tax_id for r in records], [9606])
        failure = searcher.last_failures[0]
        self.assertEqual(failure["exception_type"], "ValueError")
        self.assertIn("exactly one query result", failure["error"])
        self.assertNotIn("sequence retrieval", failure["error"])

    def test_missing_blastp_fails_at_construction(self):
        with patch("lverage.blast.shutil.which",
                   side_effect=lambda path: None if path == "blastp" else f"/resolved/{path}"):
            with self.assertRaisesRegex(FileNotFoundError, "blastp"):
                self.make()

    def test_unreadable_species_database_fails_at_construction(self):
        import lverage.blast as blast_module
        run_before = blast_module.subprocess.run.side_effect

        def info_fails(command, **kwargs):
            if "-info" in command and "/cache/10090/proteins" in command:
                raise subprocess.CalledProcessError(2, command, stderr="No alias or index file found")
            return run_before(command, **kwargs)

        blast_module.subprocess.run.side_effect = info_fails
        with self.assertRaises(subprocess.CalledProcessError):
            self.make()

    def test_unparsable_residue_count_is_rejected(self):
        import lverage.blast as blast_module
        run_before = blast_module.subprocess.run.side_effect

        def garbled(command, **kwargs):
            if "-info" in command:
                return SimpleNamespace(stdout="garbled")
            return run_before(command, **kwargs)

        blast_module.subprocess.run.side_effect = garbled
        with self.assertRaisesRegex(ValueError, "total residue count.*/cache/9606/proteins"):
            self.make()

    def test_constructor_requires_exactly_one_layout_and_matching_tax_ids(self):
        with self.assertRaisesRegex(ValueError, "exactly one.*'combined'"):
            LocalBlastSearcher("combined", self.species, species_databases=self.databases)
        with self.assertRaisesRegex(ValueError, "exactly one"):
            LocalBlastSearcher(species_map=self.species)
        with self.assertRaisesRegex(ValueError, "10090"):
            LocalBlastSearcher(species_map=self.species, species_databases={9606: "/cache/9606/proteins"})
        with self.assertRaisesRegex(ValueError, "not in species_map"):
            LocalBlastSearcher(species_map=self.species,
                               species_databases={**self.databases, 7955: "/z"})
        with self.assertRaisesRegex(ValueError, "more than one name"):
            LocalBlastSearcher(species_map={"Homo sapiens": 9606, "Human": 9606},
                               species_databases={9606: "/cache/9606/proteins"})

    def test_invalid_species_databases_name_parameter_and_value(self):
        cases = [
            ({}, "species_databases", {}),
            ([("x", 1)], "species_databases", [("x", 1)]),
            ({"9606": "/a", 10090: "/b"}, "species_databases", "9606"),
            ({True: "/a", 10090: "/b"}, "species_databases", True),
            ({9606: "", 10090: "/b"}, "species_databases", ""),
            ({9606: None, 10090: "/b"}, "species_databases", None),
        ]
        for value, name, bad in cases:
            with self.subTest(value=value):
                with self.assertRaises(ValueError) as raised:
                    LocalBlastSearcher(species_map=self.species, species_databases=value)
                self.assertIn(name, str(raised.exception))
                self.assertIn(repr(bad), str(raised.exception))
        with self.assertRaisesRegex(ValueError, "database_path must be a nonempty string, got ''"):
            LocalBlastSearcher("", self.species)

    def test_combined_mode_has_no_dbsize(self):
        combined = LocalBlastSearcher("/cache/9606/proteins", self.species)
        self.assertEqual(combined.mode, "combined")
        self.assertIsNone(combined.dbsize)
        self.calls.clear()
        self.results["/cache/9606/proteins"] = [hit("NP_1", "protein [Homo sapiens]")]
        records = combined.get_orthologs("QUERY")
        self.assertEqual([r.species_name for r in records], ["Homo sapiens"])
        blastp = [c for c in self.calls if c[0].endswith("blastp")]
        self.assertEqual(len(blastp), 1)
        self.assertNotIn("-dbsize", blastp[0])
        # Combined default: max(top_n * species, 500).
        self.assertEqual(blastp[0][blastp[0].index("-max_target_seqs") + 1],
                         str(DEFAULT_MAX_TARGET_SEQS))


def _empty_pipeline():
    from lverage.domain_scanner import DomainScannerTemplate
    from lverage.motif_database import MotifDBTemplate
    from lverage.orf_searcher import OrfSearcherTemplate
    from lverage.ortholog_searcher import OrthologSearcherTemplate
    from lverage.pipeline import Lverage

    class NoOrfs(OrfSearcherTemplate):
        def get_orfs(self, sequence):
            return []

    class NoDomains(DomainScannerTemplate):
        def get_domains(self, sequence):
            return []

    class NoOrthologs(OrthologSearcherTemplate):
        def get_orthologs(self, sequence):
            return []

    class NoMotifs(MotifDBTemplate):
        name = "StubJASPAR"

        def check_species_validity(self, species_tax_id):
            return True

        def search(self, request):
            return []

    return Lverage(motif_database_list=[NoMotifs()], orf_searcher=NoOrfs(),
                   domain_scanner=NoDomains(), ortholog_searcher=NoOrthologs())


class CliPerSpeciesTests(CacheTestCase):

    def setUp(self):
        super().setUp()
        self.input_dir = self.root / "inputs"
        self.input_dir.mkdir()
        (self.input_dir / "gene.fa").write_text(">gene\nACGT\n")
        self.pfam = self.root / "pfam"
        self.pfam.mkdir()
        self.species_map = self.root / "species.json"
        self.species_map.write_text('{"Homo sapiens": 9606, "Mus musculus": 10090}')
        env = patch.dict(os.environ, {}, clear=False)
        env.start()
        self.addCleanup(env.stop)
        os.environ.pop("LVERAGE_CACHE_DIR", None)

    def args(self, *extra, output="out"):
        return ["--input-dir", str(self.input_dir), "--species-map", str(self.species_map),
                "--pfam-db", str(self.pfam), "--output-dir", str(self.root / output), *extra]

    def run_main(self, argv, pipeline=None):
        stderr, stdout = io.StringIO(), io.StringIO()
        pipeline = pipeline or _empty_pipeline()
        with patch("lverage.cli._build_pipeline", return_value=pipeline) as build, \
                redirect_stderr(stderr), redirect_stdout(stdout):
            code = main(argv)
        return code, stdout.getvalue(), stderr.getvalue(), build

    def test_blast_db_and_cache_are_mutually_exclusive(self):
        with redirect_stderr(io.StringIO()) as stderr, self.assertRaises(SystemExit) as raised:
            build_parser().parse_args(self.args("--blast-db", str(self.root / "db"),
                                                "--blast-db-cache", str(self.cache)))
        self.assertEqual(raised.exception.code, 2)
        self.assertIn("not allowed with", stderr.getvalue())

    def test_refresh_cannot_be_combined_with_blast_db(self):
        code, _, stderr, build = self.run_main(self.args("--blast-db", str(self.root / "db"),
                                                         "--refresh-blast-db"))
        self.assertEqual(code, 2)
        self.assertIn("--refresh-blast-db", stderr)
        self.assertFalse((self.root / "out").exists())
        build.assert_not_called()

    def test_combined_mode_still_works_and_builds_nothing(self):
        code, _, _, build = self.run_main(self.args("--blast-db", str(self.root / "db")))
        self.assertEqual(code, 0)
        self.assertEqual(self.tools.calls, [])
        self.assertEqual(build.call_args.args[2]["mode"], "combined")
        metadata = json.loads((self.root / "out" / "metadata.json").read_text())
        self.assertEqual(metadata["references"]["blast_database_prefix"], str(self.root / "db"))
        self.assertEqual(metadata["references"]["blast_databases"]["mode"], "combined")
        self.assertEqual(metadata["references"]["blast_databases"]["species_databases"], [])

    def test_per_species_mode_builds_into_flag_cache_and_records_manifests(self):
        code, _, _, build = self.run_main(self.args("--blast-db-cache", str(self.cache)))
        self.assertEqual(code, 0)
        prepared = build.call_args.args[2]
        self.assertEqual(prepared["mode"], "per-species")
        self.assertEqual(sorted(prepared["databases"]), [9606, 10090])
        metadata = json.loads((self.root / "out" / "metadata.json").read_text())
        references = metadata["references"]["blast_databases"]
        self.assertEqual(references["cache_directory"], str(self.cache))
        self.assertEqual([(d["tax_id"], d["species_name"], d["built_this_run"])
                          for d in references["species_databases"]],
                         [(9606, "Homo sapiens", True), (10090, "Mus musculus", True)])
        self.assertEqual(references["species_databases"][0]["manifest"],
                         blast_db.find_cached_database(self.cache, 9606).manifest)
        self.assertIsNone(metadata["references"]["blast_database_prefix"])

    def test_notice_is_printed_once_before_any_download(self):
        order = []
        original = self.tools.run

        def run(command, **kwargs):
            if "download" in command:
                order.append("download")
            return original(command, **kwargs)

        self.patch_tools(SimpleNamespace(which=self.tools.which, run=run))

        stderr = io.StringIO()

        class Recorder(io.StringIO):
            def write(inner, text):
                if "downloading NCBI RefSeq reference proteomes" in text:
                    order.append("notice")
                stderr.write(text)
                return len(text)

        with patch("lverage.cli._build_pipeline", return_value=_empty_pipeline()), \
                redirect_stderr(Recorder()), redirect_stdout(io.StringIO()):
            code = main(self.args("--blast-db-cache", str(self.cache)))
        self.assertEqual(code, 0)
        self.assertEqual(order, ["notice", "download", "download"])
        notice = [line for line in stderr.getvalue().splitlines()
                  if "downloading NCBI RefSeq reference proteomes" in line]
        self.assertEqual(len(notice), 1)
        self.assertIn("2 species (tax IDs 9606, 10090)", notice[0])
        self.assertIn(str(self.cache), notice[0])

    def test_no_notice_when_every_database_is_cached(self):
        self.run_main(self.args("--blast-db-cache", str(self.cache)))
        code, _, stderr, _ = self.run_main(self.args("--blast-db-cache", str(self.cache), output="out2"))
        self.assertEqual(code, 0)
        self.assertNotIn("downloading", stderr)

    def test_notice_names_only_the_species_still_to_build(self):
        blast_db.build_species_database(9606, self.cache)
        _, _, stderr, _ = self.run_main(self.args("--blast-db-cache", str(self.cache)))
        self.assertIn("for 1 species (tax IDs 10090)", stderr)

    def test_cache_env_var_is_used_and_second_run_reuses_cache(self):
        os.environ["LVERAGE_CACHE_DIR"] = str(self.cache)
        self.assertEqual(self.run_main(self.args())[0], 0)
        downloads = len(self.tools.downloads)
        self.assertEqual(downloads, 2)
        self.assertEqual(self.run_main(self.args(output="out2"))[0], 0)
        self.assertEqual(len(self.tools.downloads), downloads)
        metadata = json.loads((self.root / "out2" / "metadata.json").read_text())
        self.assertEqual([d["built_this_run"] for d in
                          metadata["references"]["blast_databases"]["species_databases"]], [False, False])

    def test_refresh_flag_rebuilds(self):
        self.run_main(self.args("--blast-db-cache", str(self.cache)))
        self.run_main(self.args("--blast-db-cache", str(self.cache), "--refresh-blast-db", output="out2"))
        self.assertEqual(len(self.tools.downloads), 4)
        metadata = json.loads((self.root / "out2" / "metadata.json").read_text())
        self.assertTrue(metadata["references"]["blast_databases"]["refresh_requested"])

    def test_offline_preflight_fails_with_exit_two_and_no_output(self):
        self.tools.download_error = subprocess.CalledProcessError(
            1, "datasets", stderr="Error: dial tcp: lookup api.ncbi.nlm.nih.gov: no such host")
        code, _, stderr, build = self.run_main(self.args("--blast-db-cache", str(self.cache)))
        self.assertEqual(code, 2)
        self.assertFalse((self.root / "out").exists())
        build.assert_not_called()
        self.assertIn("9606, 10090", stderr)
        self.assertIn("lverage build-blast-db", stderr)
        self.assertIn(str(self.cache), stderr)

    def test_missing_datasets_fails_preflight_for_uncached_species_only(self):
        blast_db.build_species_database(9606, self.cache)
        self.patch_tools(SimpleNamespace(
            which=lambda name: None if name == "datasets" else f"/fake/{name}",
            run=self.tools.run))
        code, _, stderr, _ = self.run_main(self.args("--blast-db-cache", str(self.cache)))
        self.assertEqual(code, 2)
        self.assertFalse((self.root / "out").exists())
        self.assertIn("tax ID(s) 10090 ", stderr)
        self.assertIn("datasets", stderr)
        self.assertIn("lverage build-blast-db", stderr)

    def test_makeblastdb_failure_fails_preflight_with_advice(self):
        self.tools.makeblastdb_error = subprocess.CalledProcessError(1, "makeblastdb", stderr="disk quota exceeded")
        code, _, stderr, build = self.run_main(self.args("--blast-db-cache", str(self.cache)))
        self.assertEqual(code, 2)
        self.assertFalse((self.root / "out").exists())
        build.assert_not_called()
        self.assertIn("disk quota exceeded", stderr)
        self.assertIn("lverage build-blast-db", stderr)

    def test_metadata_schema_version_is_unchanged(self):
        self.run_main(self.args("--blast-db-cache", str(self.cache)))
        metadata = json.loads((self.root / "out" / "metadata.json").read_text())
        self.assertEqual(metadata["schema_version"], METADATA_SCHEMA_VERSION)

    def test_repeated_tax_id_is_rejected_in_per_species_mode(self):
        self.species_map.write_text('{"Homo sapiens": 9606, "Human": 9606}')
        code, _, stderr, _ = self.run_main(self.args("--blast-db-cache", str(self.cache)))
        self.assertEqual(code, 2)
        self.assertIn("one species name per tax ID", stderr)
        self.assertEqual(self.tools.calls, [])

    def test_build_pipeline_passes_species_databases(self):
        from lverage.cli import _build_pipeline, _prepare_blast_databases
        parsed = build_parser().parse_args(self.args("--blast-db-cache", str(self.cache)))
        species = {"Homo sapiens": 9606, "Mus musculus": 10090}
        prepared = _prepare_blast_databases(parsed, species, self.species_map)
        with patch("lverage.blast.LocalBlastSearcher") as searcher, \
                patch("lverage.pfam.LocalPfamScanner"), patch("lverage.orf_searcher.OrffinderOrfSearcher"), \
                patch("lverage.jaspar.Jaspar2026MotifDB"), patch("lverage.pipeline.Lverage"):
            _build_pipeline(parsed, species, prepared)
        kwargs = searcher.call_args.kwargs
        self.assertNotIn("database_path", kwargs)
        self.assertEqual(kwargs["species_databases"], {
            9606: str(blast_db.species_database_dir(self.cache, 9606) / "proteins"),
            10090: str(blast_db.species_database_dir(self.cache, 10090) / "proteins"),
        })

    def test_build_blast_db_subcommand_fills_cache_without_genes(self):
        stdout, stderr = io.StringIO(), io.StringIO()
        with patch("lverage.cli._build_pipeline") as build, \
                redirect_stdout(stdout), redirect_stderr(stderr):
            code = main(["build-blast-db", "--species-map", str(self.species_map),
                         "--blast-db-cache", str(self.cache)])
        self.assertEqual(code, 0)
        build.assert_not_called()
        self.assertIn("9606\tHomo sapiens\tbuilt\tGCF_000001405.40", stdout.getvalue())
        self.assertIsNotNone(blast_db.find_cached_database(self.cache, 10090))
        with redirect_stdout(stdout), redirect_stderr(stderr):
            self.assertEqual(main(["build-blast-db", "--species-map", str(self.species_map),
                                   "--blast-db-cache", str(self.cache)]), 0)
        self.assertIn("10090\tMus musculus\tcached", stdout.getvalue())

    def test_build_blast_db_subcommand_reports_failure_with_exit_two(self):
        self.tools.download_error = subprocess.CalledProcessError(1, "datasets", stderr="offline")
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()) as stderr:
            code = main(["build-blast-db", "--species-map", str(self.species_map),
                         "--blast-db-cache", str(self.cache)])
        self.assertEqual(code, 2)
        self.assertIn("offline", stderr.getvalue())
        self.assertIn("9606, 10090", stderr.getvalue())
        self.assertNotIn("lverage build-blast-db", stderr.getvalue())


_REAL_TOOLS = ("datasets", "makeblastdb", "blastdbcmd", "blastp")
_MISSING_REAL_TOOLS = [tool for tool in _REAL_TOOLS if shutil.which(tool) is None]


@unittest.skipUnless(
    os.environ.get("LVERAGE_TEST_BUILD_BLAST_DB") == "1" and not _MISSING_REAL_TOOLS,
    "real-tool test is opt-in: set LVERAGE_TEST_BUILD_BLAST_DB=1 with network access"
    + (f"; not installed: {', '.join(_MISSING_REAL_TOOLS)}" if _MISSING_REAL_TOOLS else ""),
)
class RealToolBuildTests(unittest.TestCase):
    """Opt-in: downloads a small real proteome. Set LVERAGE_TEST_TAX_ID to choose one."""

    def test_build_and_search_real_species_database(self):
        tax_id = int(os.environ.get("LVERAGE_TEST_TAX_ID", "559292"))  # S. cerevisiae S288C
        with tempfile.TemporaryDirectory() as cache:
            try:
                database = blast_db.build_species_database(tax_id, cache)
            except blast_db.DownloadError as error:
                self.skipTest(f"no network access: {error}")
            self.assertTrue(database.built)
            self.assertGreater(database.manifest["protein_count"], 1000)
            again = blast_db.build_species_database(tax_id, cache)
            self.assertFalse(again.built)
            first_id = subprocess.run(
                ["blastdbcmd", "-db", database.prefix, "-entry", "all", "-outfmt", "%a"],
                capture_output=True, text=True, check=True,
            ).stdout.split()[0]
            sequence = subprocess.run(
                ["blastdbcmd", "-db", database.prefix, "-entry", first_id, "-outfmt", "%s"],
                capture_output=True, text=True, check=True,
            ).stdout.strip()
            searcher = LocalBlastSearcher(
                species_map={database.manifest["species_name"]: tax_id},
                species_databases={tax_id: database.prefix},
            )
            records = searcher.get_orthologs(sequence)
            self.assertTrue(records)
            self.assertEqual(records[0].species_tax_id, tax_id)
            self.assertEqual(searcher.dbsize, database.manifest["total_residues"])


if __name__ == "__main__":
    unittest.main()
