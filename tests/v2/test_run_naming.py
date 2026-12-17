import json
import os
import tempfile
import unittest
from datetime import datetime
from pathlib import Path
from unittest.mock import patch

from lverage.run_naming import (
    can_rename, default_run_name, read_run_name, rename_block_reason, rename_run, run_owner,
    validate_run_name)


class ValidateTests(unittest.TestCase):
    def test_valid(self):
        for name in ("lverage.20261201_1530", "HoxA13_test-2", "a", "9x", "a" * 100):
            self.assertEqual(validate_run_name(name), name)
        self.assertEqual(validate_run_name("  padded  "), "padded")

    def test_invalid(self):
        for name in ("", " ", "..", ".", "a/b", "a b", ".hidden", "-x", "a" * 101, "a\\b"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                validate_run_name(name)

    def test_default_run_name(self):
        self.assertEqual(default_run_name(datetime(2026, 12, 1, 15, 30)),
                         "lverage.20261201_1530")
        self.assertRegex(default_run_name(), r"^lverage\.\d{8}_\d{4}$")


class RunFolderCase(unittest.TestCase):
    def setUp(self):
        handle = tempfile.TemporaryDirectory()
        self.addCleanup(handle.cleanup)
        self.root = Path(handle.name)

    def make_run(self, name="old", **metadata):
        run = self.root / name
        run.mkdir()
        (run / "results.csv").write_text("x\n")
        (run / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
        return run

    def metadata(self, run):
        return json.loads((run / "metadata.json").read_text())


class ReadRunNameTests(RunFolderCase):
    def test_uses_metadata_name(self):
        self.assertEqual(read_run_name(self.make_run(run_name="Pretty")), "Pretty")

    def test_falls_back_to_folder_name(self):
        for index, value in enumerate((None, "", "  ", 5, ["x"])):
            with self.subTest(value=value):
                run = self.make_run(f"r{index}", run_name=value)
                self.assertEqual(read_run_name(run), f"r{index}")
        self.assertEqual(read_run_name(self.make_run("nokey", completion="x")), "nokey")
        bad = self.make_run("bad")
        (bad / "metadata.json").write_text("{not json")
        self.assertEqual(read_run_name(bad), "bad")
        (bad / "metadata.json").write_text("[1]")
        self.assertEqual(read_run_name(bad), "bad")
        missing = self.root / "missing"
        missing.mkdir()
        self.assertEqual(read_run_name(missing), "missing")


class RenameTests(RunFolderCase):
    def rename(self, run, name, user="alice"):
        with patch("lverage.run_naming.getpass.getuser", return_value=user):
            return rename_run(run, name)

    def test_success(self):
        run = self.make_run(completion="completed", submitted_by="alice",
                            run_name="old", extra={"k": 1})
        new = self.rename(run, " fresh.name ")
        self.assertEqual(new, self.root / "fresh.name")
        self.assertFalse(run.exists())
        data = self.metadata(new)
        self.assertEqual(data["run_name"], "fresh.name")
        self.assertEqual(data["extra"], {"k": 1})
        self.assertEqual(data["completion"], "completed")
        (entry,) = data["rename_history"]
        self.assertEqual((entry["from"], entry["to"], entry["by"]),
                         ("old", "fresh.name", "alice"))
        self.assertTrue(entry["at"])
        self.assertTrue((new / "metadata.json").read_text().startswith("{\n  \""))
        again = self.rename(new, "third")
        self.assertEqual(len(self.metadata(again)["rename_history"]), 2)
        self.assertEqual([p.name for p in again.iterdir() if p.name.startswith(".")], [])

    def test_other_submitter_refused(self):
        run = self.make_run(completion="completed", submitted_by="alice")
        with self.assertRaises(ValueError) as ctx:
            self.rename(run, "new", user="bob")
        self.assertEqual(str(ctx.exception), "only alice (who submitted this run) can rename it")
        self.assertTrue(run.exists())
        self.assertNotIn("run_name", self.metadata(run))
        with patch("lverage.run_naming.getpass.getuser", return_value="bob"):
            self.assertFalse(can_rename(run))
            self.assertEqual(run_owner(run), "alice")
        with patch("lverage.run_naming.getpass.getuser", return_value="alice"):
            self.assertTrue(can_rename(run))

    def test_folder_owner_fallback_without_submitted_by(self):
        run = self.make_run(completion="completed")
        if run_owner(run) is None:
            self.skipTest("folder owner unavailable on this platform")
        owner = run_owner(run)
        with patch("lverage.run_naming.getpass.getuser", return_value=owner):
            self.assertTrue(can_rename(run))
        if not hasattr(os, "getuid"):
            self.skipTest("no os.getuid")
        with patch("lverage.run_naming.getpass.getuser", return_value=owner + "-other"):
            self.assertTrue(can_rename(run))  # decided by uid, not by name
        with patch("lverage.run_naming.os.getuid", return_value=os.getuid() + 1):
            self.assertFalse(can_rename(run))
            with self.assertRaises(ValueError) as ctx:
                rename_run(run, "new")
        self.assertIn(f"only {owner} (who submitted this run)", str(ctx.exception))

    def test_owner_unknown_allows(self):
        run = self.make_run(completion="completed")
        with patch("lverage.run_naming._folder_owner", return_value=(None, None)):
            self.assertTrue(can_rename(run))
            self.assertIsNone(run_owner(run))

    def test_uid_comparison_when_pwd_unavailable(self):
        run = self.make_run(completion="completed")
        with patch("lverage.run_naming.pwd", None):
            if not hasattr(os, "getuid"):
                self.skipTest("no os.getuid")
            self.assertTrue(can_rename(run))
            with patch("lverage.run_naming.os.getuid", return_value=os.getuid() + 1):
                self.assertFalse(can_rename(run))

    def test_target_exists(self):
        run = self.make_run(submitted_by="alice")
        (self.root / "taken").mkdir()
        with self.assertRaises(ValueError) as ctx:
            self.rename(run, "taken")
        self.assertIn("already exists", str(ctx.exception))
        self.assertNotIn("run_name", self.metadata(run))

    def test_in_progress_refused(self):
        run = self.make_run(completion="in-progress", submitted_by="alice")
        with self.assertRaises(ValueError) as ctx:
            self.rename(run, "new")
        self.assertIn("in progress", str(ctx.exception))
        self.assertTrue(run.exists())

    def test_not_a_run_folder(self):
        plain = self.root / "plain"
        plain.mkdir()
        for target in (plain, self.root / "nope"):
            with self.subTest(target=target), self.assertRaises(ValueError):
                self.rename(target, "new")
        bad = self.make_run("bad")
        (bad / "metadata.json").write_text("{nope")
        with self.assertRaises(ValueError):
            self.rename(bad, "new")

    def test_bad_name(self):
        run = self.make_run(submitted_by="alice")
        with self.assertRaises(ValueError):
            self.rename(run, "a/b")
        self.assertTrue(run.exists())

    def test_same_name_is_a_noop(self):
        run = self.make_run(submitted_by="alice")
        before = (run / "metadata.json").read_text()
        self.assertEqual(self.rename(run, "old"), run)
        self.assertEqual((run / "metadata.json").read_text(), before)

    def test_rename_failure_restores_metadata(self):
        run = self.make_run(submitted_by="alice", completion="completed")
        before = (run / "metadata.json").read_text()
        with patch("lverage.run_naming.os.rename", side_effect=OSError("denied")):
            with self.assertRaises(OSError):
                self.rename(run, "new")
        self.assertEqual((run / "metadata.json").read_text(), before)
        self.assertEqual([p.name for p in run.iterdir() if p.name.startswith(".")], [])

    def test_uid_decides_when_names_would_disagree(self):
        run = self.make_run(completion="completed")
        if not hasattr(os, "getuid"):
            self.skipTest("no os.getuid")
        with patch("lverage.run_naming.getpass.getuser", return_value="someone-else"):
            self.assertTrue(can_rename(run))
        with patch("lverage.run_naming.os.getuid", return_value=os.getuid() + 1):
            self.assertFalse(can_rename(run))

    def test_planted_temp_symlink_is_not_followed(self):
        run = self.make_run(submitted_by="alice", completion="completed")
        precious = self.root / "precious.txt"
        precious.write_text("keep me")
        try:
            (run / ".metadata.json.tmp").symlink_to(precious)
        except (OSError, NotImplementedError):
            self.skipTest("symlinks unsupported")
        new = self.rename(run, "renamed")
        self.assertEqual(precious.read_text(), "keep me")
        self.assertTrue(new.is_dir())
        self.assertTrue((new / "metadata.json").is_file())
        self.assertFalse((new / "metadata.json").is_symlink())
        self.assertEqual(self.metadata(new)["run_name"], "renamed")

    def test_symlinked_run_folder_refused(self):
        run = self.make_run(submitted_by="alice", completion="completed")
        link = self.root / "link"
        try:
            link.symlink_to(run)
        except (OSError, NotImplementedError):
            self.skipTest("symlinks unsupported")
        before = (run / "metadata.json").read_text()
        with self.assertRaises(ValueError) as ctx:
            self.rename(link, "other")
        self.assertIn("symbolic link", str(ctx.exception))
        self.assertTrue(link.is_symlink())
        self.assertTrue(run.is_dir())
        self.assertFalse((self.root / "other").exists())
        self.assertEqual((run / "metadata.json").read_text(), before)
        with patch("lverage.run_naming.getpass.getuser", return_value="alice"):
            self.assertFalse(can_rename(link))
        self.assertIn("symbolic link", rename_block_reason(link))

    def test_dot_path_renames_the_current_run(self):
        run = self.make_run(submitted_by="alice", completion="completed")
        previous = os.getcwd()
        os.chdir(run)
        try:
            new = self.rename(".", "dotted")
        finally:
            os.chdir(previous)
        self.assertEqual(new.resolve(), (self.root / "dotted").resolve())
        self.assertEqual(self.metadata(new)["run_name"], "dotted")
        self.assertFalse(run.exists())

    def test_dot_path_in_non_run_folder_is_not_a_run_folder(self):
        plain = self.root / "plain"
        plain.mkdir()
        previous = os.getcwd()
        os.chdir(plain)
        try:
            for path in (".", "..", "./", "sub/.."):
                with self.subTest(path=path), self.assertRaises(ValueError) as ctx:
                    self.rename(path, "x")
                self.assertIn("not a run folder", str(ctx.exception))
        finally:
            os.chdir(previous)

    def test_target_created_just_before_rename(self):
        run = self.make_run(submitted_by="alice", completion="completed")
        before = (run / "metadata.json").read_text()
        target = self.root / "late"
        real_lexists = os.path.lexists
        calls = []

        def lexists(path):
            calls.append(path)
            if len(calls) == 2:
                target.mkdir()
            return real_lexists(path)

        with patch("lverage.run_naming.os.path.lexists", side_effect=lexists):
            with self.assertRaises(ValueError) as ctx:
                self.rename(run, "late")
        self.assertIn("already exists", str(ctx.exception))
        self.assertEqual((run / "metadata.json").read_text(), before)

    def test_failed_restore_keeps_original_error_with_note(self):
        run = self.make_run(submitted_by="alice", completion="completed")
        import lverage.run_naming as module
        real = module._write_metadata
        calls = []

        def writer(*args, **kwargs):
            calls.append(1)
            if len(calls) == 2:
                raise OSError("disk full")
            return real(*args, **kwargs)

        with patch("lverage.run_naming.os.rename", side_effect=OSError("denied")), \
                patch("lverage.run_naming._write_metadata", side_effect=writer):
            with self.assertRaises(OSError) as ctx:
                self.rename(run, "new")
        self.assertEqual(str(ctx.exception), "denied")
        self.assertTrue(any("restoring metadata.json also failed: disk full" in n
                            for n in ctx.exception.__notes__))

    def test_bom_metadata_can_be_renamed(self):
        run = self.make_run(submitted_by="alice", completion="completed", run_name="bommed")
        text = (run / "metadata.json").read_text()
        (run / "metadata.json").write_bytes(b"\xef\xbb\xbf" + text.encode())
        self.assertEqual(read_run_name(run), "bommed")
        new = self.rename(run, "unbommed")
        self.assertEqual(self.metadata(new)["run_name"], "unbommed")
        self.assertEqual(self.metadata(new)["rename_history"][0]["from"], "bommed")


class BlockReasonTests(RunFolderCase):
    def reason(self, run, user="alice"):
        with patch("lverage.run_naming.getpass.getuser", return_value=user):
            return rename_block_reason(run)

    def test_allowed(self):
        run = self.make_run(submitted_by="alice", completion="completed")
        self.assertIsNone(self.reason(run))

    def test_missing_metadata(self):
        plain = self.root / "plain"
        plain.mkdir()
        self.assertIn("no metadata.json", self.reason(plain))

    def test_in_progress(self):
        run = self.make_run(submitted_by="alice", completion="in-progress")
        self.assertIn("still in progress", self.reason(run))
        self.assertFalse(can_rename(run))

    def test_other_owner(self):
        run = self.make_run(submitted_by="alice", completion="completed")
        self.assertEqual(self.reason(run, user="bob"),
                         "Submitted by alice; only they can rename this run.")


class AtomicWriteModeTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def current_umask(self):
        previous = os.umask(0)
        os.umask(previous)
        return previous

    @unittest.skipUnless(hasattr(os, "fchmod"), "needs os.fchmod")
    def test_a_new_file_gets_the_normal_mode_not_owner_only(self):
        from lverage.run_naming import write_text_atomically
        target = self.root / "new.html"
        write_text_atomically(target, "x")
        self.assertEqual(target.stat().st_mode & 0o777, 0o666 & ~self.current_umask())

    @unittest.skipUnless(hasattr(os, "fchmod"), "needs os.fchmod")
    def test_an_existing_file_keeps_its_mode(self):
        from lverage.run_naming import write_text_atomically
        target = self.root / "old.html"
        target.write_text("old")
        os.chmod(target, 0o640)
        write_text_atomically(target, "new")
        self.assertEqual(target.read_text(), "new")
        self.assertEqual(target.stat().st_mode & 0o777, 0o640)

    def test_it_still_writes_where_fchmod_is_missing(self):
        from lverage.run_naming import write_text_atomically
        target = self.root / "win.html"
        with patch("lverage.run_naming.os") as fake_os:
            fake_os.fchmod = None
            del fake_os.fchmod
            fake_os.fdopen = os.fdopen
            fake_os.fsync = os.fsync
            fake_os.replace = os.replace
            fake_os.unlink = os.unlink
            write_text_atomically(target, "ok")
        self.assertEqual(target.read_text(), "ok")


if __name__ == "__main__":
    unittest.main()
