"""Write a run's circos overview as one standalone HTML file (no server needed).

The file holds the interactive circos plot and, below it, the result rows behind
whatever is locked on the plot, with sequence logos and a CSV download. It opens by
double-click in any modern browser and can be shared as a single file. This module
imports neither streamlit nor pandas.
"""

import argparse
import base64
from html import escape
import json
from pathlib import Path
import sys

from .bundle import (BASES, BundleError, MATRIX_ID_COLUMN, NICKNAME_COLUMN, PFM_COLUMN,
                     load_bundle, ordered_columns, parse_pfm)
from .motif_formats import to_jaspar, to_matrix_csv, to_meme, to_transfac
from .theme import load_logo_bytes
from .circos import (
    GENE, MOTIF_CLASS, MOTIF_NAME, UNCLASSIFIED, circos_data, data_json, motif_classes)
from .overview import infer_species
from lverage.cli import RESULT_HEADERS
from lverage.run_naming import write_text_atomically

COMPONENT_DIR = Path(__file__).with_name("circos_component")
# The table shows the compact results.csv columns plus the E-value, as in the viewer;
# the CSV download keeps every column but the PFM.
TABLE_COLUMNS = (tuple(c for c in RESULT_HEADERS if c != PFM_COLUMN)
                 + ("BLAST E-value", NICKNAME_COLUMN))
SHORT_HEADERS = {"JASPAR Tool DBD Identity Ratio": "JASPAR IR",
                 "Global Alignment Identity Percent": "Global ID %"}
DEFAULT_NAME = "lverage_report.html"

REPORT_CSS = """
  body { background: var(--bg); }
  .lv-head { padding: 18px 22px 16px; margin: 12px 14px 4px; background: #A9A99A; border-radius: 12px;
             display: flex; align-items: center; gap: 18px; }
  .lv-brand img { display: block; height: 58px; width: auto; background: #FFFFFF; border-radius: 10px;
                  padding: 8px 10px; forced-color-adjust: none; }
  .lv-head h1 { margin: 0 0 4px; color: #1F2A2E; }
  .lv-head p { margin: 0; color: #1F2A2E; opacity: 0.9; font-size: 13px; }
  .lv-head h1 { font-size: 28px; }
  h2.lv-fig, #lv-rows h2 { font-size: 21px; font-weight: 650; margin: 0; }
  h2.lv-fig { padding: 14px 20px 0; }
  .lv-name { margin: 0 0 2px; font-size: 14px; }
  .lv-side .lv-h3b { margin-top: 4px; }
  .lv-cap { padding: 4px 20px 0; color: var(--ink2); font-size: 13px; }
  #lv-rows { padding: 12px 20px 28px; }
  #lv-rows h2 { margin: 6px 0 8px; }
  .lv-tools { display: flex; flex-wrap: wrap; gap: 8px 18px; align-items: center; margin-bottom: 8px;
              font-size: 13px; }
  .lv-tools .lv-count { color: var(--ink2); }
  .lv-hint { color: var(--ink2); font-size: 13px; }
  .lv-wrap { overflow: auto; max-height: 720px; border: 1px solid var(--grid); border-radius: 8px; }
  table.lv { border-collapse: collapse; width: 100%; font-size: 12.5px; }
  table.lv th { position: sticky; top: 0; background: var(--panel); text-align: left; padding: 6px 8px;
                border-bottom: 1px solid var(--grid); cursor: pointer; white-space: nowrap; z-index: 1; }
  table.lv th[aria-sort="ascending"]::after { content: " \\25B2"; font-size: 10px; }
  table.lv th[aria-sort="descending"]::after { content: " \\25BC"; font-size: 10px; }
  table.lv td { padding: 4px 8px; border-bottom: 1px solid var(--grid); vertical-align: middle; }
  table.lv td.num { text-align: right; font-variant-numeric: tabular-nums; }
  table.lv td.logo { background: var(--lg-bg); padding: 2px 6px; }
  table.lv td.desc { max-width: 340px; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
  .lv-more { margin-top: 8px; }
  .lv-split { display: grid; grid-template-columns: minmax(0, 62fr) minmax(0, 38fr); gap: 14px; align-items: start; }
  @media (max-width: 900px) { .lv-split { grid-template-columns: minmax(0, 1fr); } }
  table.lv tbody tr { cursor: pointer; }
  table.lv tbody tr:hover td { background: var(--panel); }
  table.lv tbody tr.on td { background: var(--panel); box-shadow: inset 0 -2px 0 var(--ink2); }
  .lv-side { border: 1px solid var(--grid); border-radius: 8px; padding: 12px 14px; position: sticky; top: 10px; }
  .lv-side h3 { font-size: 17px; margin: 0 0 6px; }
  .lv-side .lv-sub { color: var(--ink2); font-size: 12.5px; margin: 0 0 8px; }
  .lv-side .lv-big { background: var(--lg-bg); border: 1px solid var(--grid); border-radius: 8px; padding: 6px 8px; }
  .lv-side .lv-big-cap { color: var(--lg-ink); font-size: 12px; margin-top: 2px; }
  .lv-side .lv-save { margin: 8px 0 10px; display: flex; gap: 8px; }
  table.lv-mat { border-collapse: collapse; font-size: 12px; width: 100%; }
  table.lv-mat th, table.lv-mat td { padding: 3px 8px; border-bottom: 1px solid var(--grid); text-align: right;
                                     font-variant-numeric: tabular-nums; }
  table.lv-mat th { background: var(--panel); position: static; cursor: default; }
  table.lv td.tick, table.lv th.tick { width: 28px; text-align: center; padding: 4px; cursor: default; }
  table.lv input[type=checkbox] { cursor: pointer; }
  .lv-cmp-h { font-size: 17px; font-weight: 700; margin: 16px 0 8px; color: var(--ink); }
  .lv-mat-save { display: inline-flex; flex-wrap: wrap; gap: 8px; align-items: center; margin: 8px 0; font-size: 13px; }
  .lv-mat-tools .lv-mat-save { margin: 0 0 0 12px; }
  .lv-cmp-bar { display: flex; flex-wrap: wrap; gap: 8px 14px; align-items: center; margin: 8px 0 0; font-size: 13px; }
  .lv-cmp-bar .lv-count { color: var(--ink2); }
  button.lv-primary { background: var(--ink); color: var(--bg); border-color: var(--ink); }
  button:disabled { opacity: 0.45; cursor: default; }
  #lv-compare { padding: 4px 20px 24px; }
  #lv-compare h2 { font-size: 21px; font-weight: 650; margin: 6px 0 8px; }
  .lv-chips { display: flex; flex-wrap: wrap; gap: 6px 10px; margin: 0 0 10px; font-size: 13px; }
  .lv-chips label { border: 1px solid var(--grid); border-radius: 999px; padding: 3px 10px; background: var(--panel); }
  .lv-cmp { background: var(--lg-bg); border: 1px solid var(--grid); border-radius: 8px; padding: 10px 14px; overflow-x: auto; }
  .lv-cmp-row { display: grid; grid-template-columns: 230px max-content; align-items: center; gap: 14px;
                padding: 6px 0; border-bottom: 1px solid var(--grid); }
  .lv-cmp-row:last-child { border-bottom: 0; }
  .lv-cmp-label { font-size: 12.5px; line-height: 1.35; color: var(--ink); }
  .lv-cmp-label b { display: block; font-size: 14px; color: var(--ink); }
  .lv-cmp-ticks { display: flex; font-size: 11px; color: var(--ink); font-variant-numeric: tabular-nums; }
  .lv-cmp-ticks span { text-align: center; }
  details.lv-mats { margin-top: 12px; border: 1px solid var(--grid); border-radius: 8px; padding: 8px 12px; }
  details.lv-mats summary { cursor: pointer; font-weight: 600; }
  details.lv-mats .lv-mat-tools { display: flex; gap: 10px; align-items: center; margin: 10px 0; font-size: 13px; }
  .lv-foot { padding: 0 20px 20px; color: var(--ink2); font-size: 12px; }
"""

REPORT_JS = r"""
(function () {
  "use strict";
  var R = JSON.parse(document.getElementById("lv-rows-data").textContent);
  var col = {}; R.columns.forEach(function (c, i) { col[c] = i; });
  var shown = R.table.filter(function (c) { return c in col; });
  var NUM = {"Global Alignment Identity Percent": 1, "BLAST E-value": 1, "Query Coverage Percent": 1,
             "BLAST Identity Ratio": 1, "BLAST Identity Percent": 1, "Query Coverage Ratio": 1,
             "JASPAR Tool DBD Identity Ratio": 1};
  var PAGE = 200;
  var pins = [], limit = PAGE, sortCol = null, sortDir = 1, chosen = null;
  var ticked = [], compared = [], hiddenCmp = {};          // row indices, in the order ticked
  var COL_PX = 34;
  var $ = function (id) { return document.getElementById(id); };
  var esc = function (t) { return String(t).replace(/[&<>"']/g, function (c) {
    return {"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"}[c]; }); };

  function cell(i, name) { var k = col[name]; return k === undefined ? "" : (R.rows[i][k] || ""); }
  // The gene as shown to the reader: its nickname when it has one. Matching and file names use the real id.
  function geneShown(i) { return cell(i, "Nickname") || cell(i, "Gene"); }
  function matches(node, i) {
    var cut = node.indexOf(":"), kind = node.slice(0, cut), value = node.slice(cut + 1);
    if (kind === "q") return cell(i, "Gene") === value;
    if (kind === "L") return R.species[i] === value;
    if (kind === "m") return cell(i, "Motif Name") === value;
    if (kind === "R") return cell(i, "Motif Name") !== "" && R.classes[i] === value;
    return false;
  }
  function selected() {
    if (!pins.length) return [];
    var tests = pins.map(function (p) { return p.split("|"); });
    var onlyMotif = $("lv-only-motif").checked, out = [];
    for (var i = 0; i < R.rows.length; i++) {
      if (onlyMotif && !cell(i, "Motif Name")) continue;
      if (tests.some(function (t) { return t.every(function (n) { return matches(n, i); }); })) out.push(i);
    }
    if (sortCol !== null) {
      var numeric = sortCol in NUM;
      out.sort(function (a, b) {
        var x = cell(a, sortCol), y = cell(b, sortCol);
        if (numeric) { x = parseFloat(x); y = parseFloat(y); x = isNaN(x) ? Infinity : x; y = isNaN(y) ? Infinity : y; }
        return (x < y ? -1 : x > y ? 1 : a - b) * sortDir;
      });
    }
    return out;
  }
  function describe(p) {
    var one = function (n) {
      var cut = n.indexOf(":"), kind = n.slice(0, cut), value = n.slice(cut + 1);
      var label = {q: "gene", L: "species", m: "motif", R: "class"}[kind] || "item";
      if (kind === "L" && window.LV_DATA.species[value]) value = window.LV_DATA.species[value];
      return label + " " + value;
    };
    return p.split("|").map(one).join(" → ");
  }
  function render() {
    var rows = selected();
    $("lv-locked").textContent = pins.length ? "Locked: " + pins.map(describe).join("; ") : "";
    $("lv-hint").hidden = pins.length > 0;
    $("lv-body").hidden = pins.length === 0;
    if (!pins.length) return;
    $("lv-count").textContent = rows.length.toLocaleString() + " of " + R.rows.length.toLocaleString() + " rows";
    var head = "<tr><th scope='col' class='tick' title='Tick rows to compare their motifs'>&#10003;</th>" +
      "<th scope='col'>Logo</th>" + shown.map(function (c) {
      var s = c === sortCol ? (sortDir > 0 ? "ascending" : "descending") : "none";
      var label = (R.short && R.short[c]) || c;
      return "<th scope='col' data-col='" + esc(c) + "' aria-sort='" + s + "' title='" + esc(c) + " (click to sort)'>" + esc(label) + "</th>";
    }).join("") + "</tr>";
    var api = window.__circos, body = rows.slice(0, limit).map(function (i) {
      var mid = cell(i, "Motif Matrix ID");
      var logo = mid && api && api.logoSVG ? api.logoSVG(mid, 120, 34) : "";
      var box = "<td class='tick'><input type='checkbox' data-tick='" + i + "'" +
        (ticked.indexOf(i) >= 0 ? " checked" : "") + " aria-label='Tick row " + (i + 1) + " to compare'></td>";
      return "<tr data-i='" + i + "'" + (i === chosen ? " class='on'" : "") + ">" + box + "<td class='logo'>" + logo + "</td>" + shown.map(function (c) {
        var cls = c in NUM ? "num" : c === "BLAST Description" ? "desc" : "";
        var v = cell(i, c);
        return "<td class='" + cls + "'" + (cls === "desc" ? " title='" + esc(v) + "'" : "") + ">" + esc(v) + "</td>";
      }).join("") + "</tr>";
    }).join("");
    $("lv-table").innerHTML = "<thead>" + head + "</thead><tbody>" + body + "</tbody>";
    side(rows);
    tickBar();
    var more = rows.length - limit;
    $("lv-more").hidden = more <= 0;
    $("lv-more").textContent = "Show " + Math.min(PAGE, more) + " more (" + more.toLocaleString() + " not shown)";
  }
  // Matrices: counts (from results_full.csv) where the report has them, else the
  // probabilities the logos use; saved as counts CSV, MEME, JASPAR or TRANSFAC.
  var fmtChoice = R.formats[0][0];
  function num(v) { return Number.isInteger(v) ? String(v) : String(+v.toFixed(3)); }
  function matTable(mid) {
    var c = (R.matrices[mid] || {}).counts, m = window.LV_DATA.matrices[mid];
    var cols = c ? c[0].map(function (_, k) { return [c[0][k], c[1][k], c[2][k], c[3][k]]; }) : m.p;
    return "<table class='lv-mat'><thead><tr><th>Pos</th><th>A</th><th>C</th><th>G</th><th>T</th></tr></thead><tbody>" +
      cols.map(function (col, k) {
        return "<tr><td>" + (k + 1) + "</td>" + col.map(function (v) { return "<td>" + (c ? num(v) : v.toFixed(3)) + "</td>"; }).join("") + "</tr>";
      }).join("") + "</tbody></table>";
  }
  function matKind(mid) { return R.matrices[mid] ? "Counts matrix" : "Position probability matrix"; }
  function saveTools(id) {
    return "<div class='lv-mat-save'><label>Format <select id='" + id + "-fmt'>" + R.formats.map(function (f) {
      return "<option" + (f[0] === fmtChoice ? " selected" : "") + ">" + esc(f[0]) + "</option>"; }).join("") +
      "</select></label><button type='button' id='" + id + "-save'>⬇ Save matrix</button></div>";
  }
  function wireSave(id, row) {
    var sel = $(id + "-fmt"), btn = $(id + "-save");
    if (!sel || !btn) return;
    sel.onchange = function () { fmtChoice = sel.value; };
    btn.onclick = function () {
      var i = row(), mid = cell(i, "Motif Matrix ID"), entry = R.matrices[mid];
      if (!entry) return;
      var f = R.formats.filter(function (x) { return x[0] === sel.value; })[0];
      var safe = function (t) { return String(t).replace(/[^A-Za-z0-9._-]/g, "_").replace(/^_+|_+$/g, "") || "motif"; };
      download(new Blob([entry.files[f[0]]], {type: f[1] === ".csv" ? "text/csv" : "text/plain"}),
               safe(cell(i, "Gene")) + "_" + safe(cell(i, "Motif Name")) + "_row" + (i + 1) + f[1]);
    };
  }
  function side(rows) {
    if (chosen !== null && rows.indexOf(chosen) < 0) chosen = null;
    var el = $("lv-side"), api = window.__circos;
    if (chosen === null) {
      el.innerHTML = "<h3>Motif Logo</h3><p class='lv-sub'>Click a row to see its motif logo and matrix here.</p>";
      return;
    }
    var mid = cell(chosen, "Motif Matrix ID"), m = window.LV_DATA.matrices[mid];
    var title = esc(geneShown(chosen)) + " · " + esc(cell(chosen, "BLAST Hit ID"));
    if (!mid || !m) {
      el.innerHTML = "<h3>" + title + "</h3><p class='lv-sub'>This row has no predicted motif.</p>";
      return;
    }
    el.innerHTML = "<h3>Motif Logo</h3><p class='lv-name'><b>" + esc(mid) + " " + esc(m.name || "") + "</b></p>" +
      "<p class='lv-sub'>" + title + (cell(chosen, "Motif Class") ? " · " + esc(cell(chosen, "Motif Class")) : "") + "</p>" +
      "<div class='lv-big'>" + (api ? api.logoSVG(mid, "100%", 150) : "") +
      "<div class='lv-big-cap'><b>" + esc(mid) + "</b> · sequence logo, information content (bits)</div></div>" +
      "<div class='lv-save'><button type='button' data-fmt='png'>⬇ Logo PNG</button>" +
      "<button type='button' data-fmt='svg'>⬇ Logo SVG</button></div>" +
      "<h3 class='lv-h3b'>Motif Matrix</h3><p class='lv-sub'>" + matKind(mid) + "</p>" + matTable(mid) +
      (R.matrices[mid] ? saveTools("lv-side-mat") : "");
    var at = chosen;
    wireSave("lv-side-mat", function () { return at; });
    el.querySelectorAll("button[data-fmt]").forEach(function (b) {
      b.onclick = function () { if (api && api.saveLogo) api.saveLogo(mid, b.getAttribute("data-fmt")); };
    });
  }
  function withMotif(list) {
    return list.filter(function (i) { return !!window.LV_DATA.matrices[cell(i, "Motif Matrix ID")]; });
  }
  function tickBar() {
    var n = withMotif(ticked).length, b = $("lv-compare-btn");
    b.textContent = "Add to Comparison (" + n + ")";
    b.disabled = n === 0;
    $("lv-tick-note").textContent = !ticked.length ? "Tick the boxes at the left of the rows to compare their motifs." :
      ticked.length + " row" + (ticked.length === 1 ? "" : "s") + " ticked" +
      (n === ticked.length ? "" : "; " + (ticked.length - n) + " without a motif left out") + ".";
    $("lv-untick").hidden = !ticked.length;
    $("lv-tick-csv").textContent = "⬇ Ticked CSV (" + ticked.length + ")";
    $("lv-tick-xlsx").textContent = "⬇ Ticked Excel (" + ticked.length + ")";
    $("lv-tick-csv").disabled = $("lv-tick-xlsx").disabled = !ticked.length;
  }
  function label(i) {
    var mid = cell(i, "Motif Matrix ID"), m = window.LV_DATA.matrices[mid];
    return mid + " " + ((m && m.name) || cell(i, "Motif Name"));
  }
  function compare() {
    var el = $("lv-compare"), api = window.__circos;
    el.hidden = compared.length === 0;
    if (!compared.length) return;
    var chips = compared.map(function (i) {
      return "<label><input type='checkbox' data-show='" + i + "'" + (hiddenCmp[i] ? "" : " checked") + "> " +
        esc(label(i)) + " · " + esc(geneShown(i)) + " · row " + (i + 1) + "</label>";
    }).join("");
    var shownRows = compared.filter(function (i) { return !hiddenCmp[i]; });
    var widest = 1;
    var lines = shownRows.map(function (i) {
      var mid = cell(i, "Motif Matrix ID"), n = window.LV_DATA.matrices[mid].p.length;
      widest = Math.max(widest, n);
      var details = [geneShown(i), cell(i, "Ortholog Species"),
        cell(i, "JASPAR Tool DBD Identity Ratio") ? "JASPAR IR " + cell(i, "JASPAR Tool DBD Identity Ratio") : "",
        cell(i, "Motif Class")].filter(Boolean).map(esc).join(" · ");
      return "<div class='lv-cmp-row'><div class='lv-cmp-label'><b>" + esc(label(i)) + "</b>" + details +
        "</div><div>" + api.logoSVG(mid, n * COL_PX, 96) + "</div></div>";
    });
    var ticks = "";
    for (var k = 1; k <= widest; k++) ticks += "<span style='width:" + COL_PX + "px'>" + k + "</span>";
    var ruler = "<div class='lv-cmp-row'><div class='lv-cmp-label'>Position</div><div class='lv-cmp-ticks'>" + ticks + "</div></div>";
    var options = compared.map(function (i, k) {
      return "<option value='" + i + "'>" + esc(label(i)) + " · " + esc(geneShown(i)) + " · row " + (i + 1) + "</option>";
    }).join("");
    var open = $("lv-mats") && $("lv-mats").open, pick = $("lv-mat-pick") ? $("lv-mat-pick").value : null;
    $("lv-compare-body").innerHTML =
      "<div class='lv-chips'>" + chips + "</div>" +
      "<h3 class='lv-cmp-h'>Motif Logos</h3>" +
      (lines.length ? "<div class='lv-cmp'>" + ruler + lines.join("") + "</div>" +
        "<p class='lv-hint'>Logos share one position scale (position 1 at the left), in information content (bits).</p>"
        : "<p class='lv-hint'>Tick a motif above to show it.</p>") +
      "<h3 class='lv-cmp-h'>Motif Matrices</h3>" +
      "<details class='lv-mats' id='lv-mats'" + (open ? " open" : "") + "><summary>Show Motif Matrices</summary>" +
      "<div class='lv-mat-tools'><label>Matrix to show <select id='lv-mat-pick'>" + options + "</select></label>" +
      saveTools("lv-cmp-mat") + "</div><div id='lv-mat-body'></div></details>";
    if (pick !== null && compared.indexOf(+pick) >= 0) $("lv-mat-pick").value = pick;
    matrix();
    $("lv-mat-pick").onchange = matrix;
    wireSave("lv-cmp-mat", function () { return +$("lv-mat-pick").value; });
  }
  function matrix() {
    var mid = cell(+$("lv-mat-pick").value, "Motif Matrix ID");
    $("lv-mat-body").innerHTML = matTable(mid) + "<p class='lv-hint'>" + matKind(mid) + ".</p>";
  }
  // Save a file: a hidden link kept in the page while it is clicked, the blob URL kept for a
  // minute; if the browser ignores the download attribute or blocks the click, open the file in
  // a new tab instead.
  function download(blob, name) {
    var url = URL.createObjectURL(blob), a = document.createElement("a");
    a.href = url; a.download = name; a.style.display = "none";
    try {
      if (!("download" in a)) throw new Error("download attribute not supported");
      document.body.appendChild(a); a.click();
    } catch (e) {
      if (!window.open(url, "_blank")) window.location.href = url;
    }
    setTimeout(function () { if (a.parentNode) a.parentNode.removeChild(a); }, 100);
    setTimeout(function () { URL.revokeObjectURL(url); }, 60000);
  }
  function q(v) { v = String(v); return /[",\n\r]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; }
  function csv(list, name) {
    var lines = [R.columns.map(q).join(",")];
    list.forEach(function (i) { lines.push(R.rows[i].map(q).join(",")); });
    // a byte order mark so Excel reads non-ASCII text as UTF-8, and \r\n line ends
    download(new Blob(["\ufeff" + lines.join("\r\n") + "\r\n"], {type: "text/csv"}), name + ".csv");
  }
  // A plain .xlsx (no logos) written here, so the report needs no library or server:
  // an Office Open XML workbook is a zip of a few XML files, stored uncompressed.
  var CRC = (function () {
    var t = [], c, n, k;
    for (n = 0; n < 256; n++) { c = n; for (k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; }
    return t;
  })();
  function crc32(b) {
    var c = 0xFFFFFFFF;
    for (var i = 0; i < b.length; i++) c = CRC[(c ^ b[i]) & 255] ^ (c >>> 8);
    return (c ^ 0xFFFFFFFF) >>> 0;
  }
  function zip(files) {
    var enc = new TextEncoder(), parts = [], central = [], offset = 0;
    files.forEach(function (f) {
      var name = enc.encode(f[0]), data = typeof f[1] === "string" ? enc.encode(f[1]) : f[1], crc = crc32(data);
      var head = new DataView(new ArrayBuffer(30));
      [[0, 0x04034b50, 4], [4, 20, 2], [10, 0, 2], [12, 0x21, 2], [14, crc, 4],
       [18, data.length, 4], [22, data.length, 4], [26, name.length, 2]].forEach(function (x) {
        x[2] === 4 ? head.setUint32(x[0], x[1], true) : head.setUint16(x[0], x[1], true);
      });
      var dir = new DataView(new ArrayBuffer(46));
      [[0, 0x02014b50, 4], [4, 20, 2], [6, 20, 2], [12, 0, 2], [14, 0x21, 2], [16, crc, 4],
       [20, data.length, 4], [24, data.length, 4], [28, name.length, 2], [42, offset, 4]].forEach(function (x) {
        x[2] === 4 ? dir.setUint32(x[0], x[1], true) : dir.setUint16(x[0], x[1], true);
      });
      parts.push(head, name, data); central.push(dir, name);
      offset += 30 + name.length + data.length;
    });
    var size = central.reduce(function (s, p) { return s + p.byteLength; }, 0);
    var end = new DataView(new ArrayBuffer(22));
    end.setUint32(0, 0x06054b50, true); end.setUint16(8, files.length, true);
    end.setUint16(10, files.length, true); end.setUint32(12, size, true); end.setUint32(16, offset, true);
    return new Blob(parts.concat(central, [end]),
                    {type: "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"});
  }
  function colName(k) { var s = ""; k++; while (k) { s = String.fromCharCode(65 + (k - 1) % 26) + s; k = Math.floor((k - 1) / 26); } return s; }
  function xml(t) { return String(t).replace(/[\x00-\x08\x0B\x0C\x0E-\x1F]/g, "").replace(/[&<>"]/g, function (c) {
    return {"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"}[c]; }); }
  var NUMBER = /^-?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$/;
  // Each row's motif logo goes in column A as a PNG, as in the viewer's Excel files:
  // drawn from the logo SVG on a white canvas at twice the size it is shown.
  var LOGO_COL_PX = 18, LOGO_PX = 40, ROW_PT = 34, EMU = 9525;
  function logoPNG(mid) {
    var api = window.__circos, m = window.LV_DATA.matrices[mid];
    if (!api || !api.logoSVG || !m) return Promise.resolve(null);
    var n = m.p.length, w = n * LOGO_COL_PX * 2, h = LOGO_PX * 2;
    var svg = api.logoSVG(mid, w, h, false);
    return new Promise(function (done) {
      var img = new Image();
      img.onload = function () {
        var c = document.createElement("canvas"); c.width = w; c.height = h;
        var g = c.getContext("2d"); g.fillStyle = "#ffffff"; g.fillRect(0, 0, w, h); g.drawImage(img, 0, 0, w, h);
        c.toBlob(function (blob) {
          if (!blob) { done(null); return; }
          blob.arrayBuffer().then(function (buf) { done({data: new Uint8Array(buf), n: n}); });
        }, "image/png");
      };
      img.onerror = function () { done(null); };
      img.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(svg);
    });
  }
  function xlsx(list, name, button) {
    var label = button && button.textContent;
    if (button) { button.disabled = true; button.textContent = "Preparing…"; }
    var ids = [];
    list.forEach(function (i) { var mid = cell(i, "Motif Matrix ID"); if (mid && ids.indexOf(mid) < 0) ids.push(mid); });
    return Promise.all(ids.map(logoPNG)).then(function (pngs) {
      var media = {};
      ids.forEach(function (mid, k) { if (pngs[k]) media[mid] = pngs[k]; });
      writeXlsx(list, name, media);
    }).finally(function () { if (button) { button.textContent = label; button.disabled = false; tickBar(); } });
  }
  function writeXlsx(list, name, media) {
    var ns = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"', head = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>';
    var rel = "http://schemas.openxmlformats.org/officeDocument/2006/relationships", pkg = "http://schemas.openxmlformats.org/package/2006/";
    var type = "application/vnd.openxmlformats-officedocument.";
    var columns = ["Motif Logo"].concat(R.columns);
    var row = function (r, values, header) {
      return "<row r='" + r + "'" + (header ? "" : " ht='" + ROW_PT + "' customHeight='1'") + ">" + values.map(function (v, k) {
        var ref = colName(k) + r; v = v == null ? "" : String(v);
        if (!header && k === 0) return "";              // the logo picture sits over this cell
        if (!header && NUMBER.test(v.trim())) return "<c r='" + ref + "' s='2'><v>" + v.trim() + "</v></c>";
        return "<c r='" + ref + "' t='inlineStr' s='" + (header ? 1 : 2) + "'><is><t xml:space='preserve'>" + xml(v) + "</t></is></c>";
      }).join("") + "</row>";
    };
    var rows = [row(1, columns, true)].concat(list.map(function (i, k) { return row(k + 2, [""].concat(R.rows[i])); }));
    var last = colName(columns.length - 1) + (list.length + 1);
    // pictures: one media file per motif, one anchor per row
    var mids = Object.keys(media), widest = 1, anchors = [];
    list.forEach(function (i, k) {
      var mid = cell(i, "Motif Matrix ID"), png = media[mid]; if (!png) return;
      widest = Math.max(widest, png.n);
      var cx = png.n * LOGO_COL_PX * EMU, cy = LOGO_PX * EMU, id = anchors.length + 2;
      anchors.push("<xdr:oneCellAnchor><xdr:from><xdr:col>0</xdr:col><xdr:colOff>" + 2 * EMU + "</xdr:colOff><xdr:row>" + (k + 1) +
        "</xdr:row><xdr:rowOff>" + 3 * EMU + "</xdr:rowOff></xdr:from><xdr:ext cx='" + cx + "' cy='" + cy + "'/><xdr:pic><xdr:nvPicPr>" +
        "<xdr:cNvPr id='" + id + "' name='Logo " + xml(String(mid).replace(/[^A-Za-z0-9._ -]/g, "_").slice(0, 40)) + "'/><xdr:cNvPicPr><a:picLocks noChangeAspect='1'/></xdr:cNvPicPr></xdr:nvPicPr>" +
        "<xdr:blipFill><a:blip r:embed='rId" + (mids.indexOf(mid) + 1) + "'/><a:stretch><a:fillRect/></a:stretch></xdr:blipFill><xdr:spPr>" +
        "<a:xfrm><a:off x='0' y='0'/><a:ext cx='" + cx + "' cy='" + cy + "'/></a:xfrm><a:prstGeom prst='rect'><a:avLst/></a:prstGeom></xdr:spPr></xdr:pic><xdr:clientData/></xdr:oneCellAnchor>");
    });
    var logoWidth = Math.max(12, widest * LOGO_COL_PX / 7 + 2);
    var cols = "<cols><col min='1' max='1' width='" + logoWidth.toFixed(2) + "' customWidth='1'/>" + R.columns.map(function (c, k) {
      var w = Math.min(45, Math.max(10, c.length + 2));
      return "<col min='" + (k + 2) + "' max='" + (k + 2) + "' width='" + w + "' customWidth='1'/>";
    }).join("") + "</cols>";
    var sheet = head + "<worksheet " + ns + " xmlns:r='" + rel + "'><sheetViews><sheetView workbookViewId='0'><pane xSplit='1' ySplit='1' topLeftCell='B2' " +
      "activePane='bottomRight' state='frozen'/></sheetView></sheetViews>" + cols + "<sheetData>" + rows.join("") + "</sheetData><autoFilter ref='A1:" + last + "'/>" +
      (anchors.length ? "<drawing r:id='rId1'/>" : "") + "</worksheet>";
    var files = [
      ["[Content_Types].xml", head + "<Types xmlns='" + pkg + "content-types'><Default Extension='rels' ContentType='application/vnd.openxmlformats-package.relationships+xml'/>" +
        "<Default Extension='xml' ContentType='application/xml'/><Default Extension='png' ContentType='image/png'/>" +
        "<Override PartName='/xl/workbook.xml' ContentType='" + type + "spreadsheetml.sheet.main+xml'/>" +
        "<Override PartName='/xl/worksheets/sheet1.xml' ContentType='" + type + "spreadsheetml.worksheet+xml'/><Override PartName='/xl/styles.xml' ContentType='" + type + "spreadsheetml.styles+xml'/>" +
        (anchors.length ? "<Override PartName='/xl/drawings/drawing1.xml' ContentType='" + type + "drawing+xml'/>" : "") + "</Types>"],
      ["_rels/.rels", head + "<Relationships xmlns='" + pkg + "relationships'><Relationship Id='rId1' Type='" + rel + "/officeDocument' Target='xl/workbook.xml'/></Relationships>"],
      ["xl/workbook.xml", head + "<workbook " + ns + " xmlns:r='" + rel + "'><sheets><sheet name='Results' sheetId='1' r:id='rId1'/></sheets>" +
        "<definedNames><definedName name='_xlnm._FilterDatabase' localSheetId='0' hidden='1'>Results!$A$1:$" + last.replace(/(\d+)$/, "$$$1") + "</definedName></definedNames></workbook>"],
      ["xl/_rels/workbook.xml.rels", head + "<Relationships xmlns='" + pkg + "relationships'><Relationship Id='rId1' Type='" + rel + "/worksheet' Target='worksheets/sheet1.xml'/>" +
        "<Relationship Id='rId2' Type='" + rel + "/styles' Target='styles.xml'/></Relationships>"],
      ["xl/styles.xml", head + "<styleSheet " + ns + "><fonts count='2'><font><sz val='11'/><name val='Calibri'/></font><font><b/><sz val='11'/><name val='Calibri'/></font></fonts>" +
        "<fills count='3'><fill><patternFill patternType='none'/></fill><fill><patternFill patternType='gray125'/></fill>" +
        "<fill><patternFill patternType='solid'><fgColor rgb='FFEEF5F4'/><bgColor indexed='64'/></patternFill></fill></fills>" +
        "<borders count='2'><border><left/><right/><top/><bottom/><diagonal/></border><border><left style='thin'><color auto='1'/></left><right style='thin'><color auto='1'/></right>" +
        "<top style='thin'><color auto='1'/></top><bottom style='thin'><color auto='1'/></bottom><diagonal/></border></borders>" +
        "<cellStyleXfs count='1'><xf numFmtId='0' fontId='0' fillId='0' borderId='0'/></cellStyleXfs><cellXfs count='3'><xf numFmtId='0' fontId='0' fillId='0' borderId='0' xfId='0'/>" +
        "<xf numFmtId='0' fontId='1' fillId='2' borderId='1' xfId='0' applyFont='1' applyFill='1' applyBorder='1' applyAlignment='1'><alignment vertical='center'/></xf>" +
        "<xf numFmtId='0' fontId='0' fillId='0' borderId='0' xfId='0' applyAlignment='1'><alignment vertical='center'/></xf></cellXfs>" +
        "<cellStyles count='1'><cellStyle name='Normal' xfId='0' builtinId='0'/></cellStyles></styleSheet>"],
      ["xl/worksheets/sheet1.xml", sheet]];
    if (anchors.length) {
      files.push(["xl/worksheets/_rels/sheet1.xml.rels", head + "<Relationships xmlns='" + pkg + "relationships'><Relationship Id='rId1' Type='" + rel + "/drawing' Target='../drawings/drawing1.xml'/></Relationships>"]);
      files.push(["xl/drawings/drawing1.xml", head + "<xdr:wsDr xmlns:xdr='http://schemas.openxmlformats.org/drawingml/2006/spreadsheetDrawing' " +
        "xmlns:a='http://schemas.openxmlformats.org/drawingml/2006/main' xmlns:r='" + rel + "'>" + anchors.join("") + "</xdr:wsDr>"]);
      files.push(["xl/drawings/_rels/drawing1.xml.rels", head + "<Relationships xmlns='" + pkg + "relationships'>" + mids.map(function (mid, k) {
        return "<Relationship Id='rId" + (k + 1) + "' Type='" + rel + "/image' Target='../media/image" + (k + 1) + ".png'/>"; }).join("") + "</Relationships>"]);
      mids.forEach(function (mid, k) { files.push(["xl/media/image" + (k + 1) + ".png", media[mid].data]); });
    }
    download(zip(files), name + ".xlsx");
  }
  window.__lvExport = {csv: csv, xlsx: xlsx};

  // The circos plot reports what is locked (and theme changes) through lvEmit.
  window.lvEmit = function (value) {
    if (value && value.theme) {
      try { localStorage.setItem("lverage-report-theme", value.theme); } catch (e) {}
      compare();                                  // redraw the compared logos in the new theme
    }
    var next = value && Array.isArray(value.pins) ? value.pins : [];
    if (JSON.stringify(next) !== JSON.stringify(pins)) { pins = next; limit = PAGE; }
    render();
  };
  $("lv-only-motif").onchange = function () { limit = PAGE; render(); };
  $("lv-more").onclick = function () { limit += PAGE; render(); };
  var STEM = "lverage_circos_selection";
  $("lv-csv").onclick = function () { csv(selected(), STEM); };
  $("lv-xlsx").onclick = function () { xlsx(selected(), STEM, this); };
  $("lv-tick-csv").onclick = function () { csv(ticked, STEM + "_ticked"); };
  $("lv-tick-xlsx").onclick = function () { xlsx(ticked, STEM + "_ticked", this); };
  $("lv-compare-btn").onclick = function () {
    withMotif(ticked).forEach(function (i) { if (compared.indexOf(i) < 0) compared.push(i); });
    compare();
    $("lv-compare").scrollIntoView({behavior: "smooth", block: "start"});
  };
  $("lv-untick").onclick = function () { ticked = []; render(); };
  $("lv-compare-clear").onclick = function () { compared = []; compare(); };
  $("lv-compare").addEventListener("change", function (ev) {
    var box = ev.target.closest("input[data-show]"); if (!box) return;
    hiddenCmp[+box.getAttribute("data-show")] = !box.checked;
    compare();
  });
  $("lv-table").addEventListener("click", function (ev) {
    var box = ev.target.closest("input[data-tick]");
    if (box) {
      var i = +box.getAttribute("data-tick"), at = ticked.indexOf(i);
      if (box.checked && at < 0) ticked.push(i); else if (!box.checked && at >= 0) ticked.splice(at, 1);
      tickBar(); return;
    }
    if (ev.target.closest("td.tick")) return;
    var tr = ev.target.closest("tr[data-i]");
    if (tr) { chosen = +tr.getAttribute("data-i"); render(); return; }
    var th = ev.target.closest("th[data-col]"); if (!th) return;
    var c = th.getAttribute("data-col");
    if (sortCol === c) sortDir = -sortDir; else { sortCol = c; sortDir = 1; }
    render();
  });
  render();
})();
"""

THEME_JS = """
(function () {
  var t = null;
  try { t = localStorage.getItem("lverage-report-theme"); } catch (e) {}
  if (t !== "light" && t !== "dark")
    t = window.matchMedia && matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light";
  document.documentElement.dataset.theme = t;
})();
"""


def _script_json(value):
    """Return JSON that is safe inside a ``<script>`` element."""
    text = value if isinstance(value, str) else json.dumps(value, separators=(",", ":"),
                                                          allow_nan=False)
    return text.replace("</", "<\\/").replace("<!--", "<\\u0021--")


def _row_data(bundle):
    """Return the rows for the table: columns, values, species and motif class per row."""
    columns = [c for c in ordered_columns(bundle.full_columns) if c != PFM_COLUMN]
    nicknames = bundle.gene_nicknames
    if nicknames and GENE in columns:       # the real Gene column stays; Nickname follows it
        columns.insert(columns.index(GENE) + 1, NICKNAME_COLUMN)
    classes = motif_classes(bundle.full_rows)
    rows, species, row_classes = [], [], []
    for row in bundle.full_rows:
        row = {**row, NICKNAME_COLUMN: nicknames.get(str(row.get(GENE) or ""), "")}
        rows.append([str(row.get(c) or "") for c in columns])
        species.append(infer_species(str(row.get(GENE) or "")))
        name = str(row.get(MOTIF_NAME) or "").strip()
        cls = str(row.get(MOTIF_CLASS) or "").strip()
        row_classes.append((cls or classes.get(name) or UNCLASSIFIED) if name else "")
    table = [c for c in ordered_columns(TABLE_COLUMNS) if c in columns]
    return dict(columns=columns, rows=rows, species=species, classes=row_classes,
                table=table, short=SHORT_HEADERS, matrices=_matrix_files(bundle),
                formats=[list(f) for f in MATRIX_FORMATS])


# The matrix formats the report can save, in the viewer's order and with its extensions.
MATRIX_FORMATS = (("CSV (counts)", ".csv"), ("MEME", ".meme"), ("JASPAR", ".jaspar"),
                  ("TRANSFAC", ".transfac"))


def _matrix_files(bundle):
    """Return, per motif matrix ID, its counts and the text of each save format.

    The files are written here by the same code as the viewer's "Save matrix", with
    the matrix ID as the motif ID and the motif name as its name.
    """
    out = {}
    for row in bundle.full_rows:
        mid = str(row.get(MATRIX_ID_COLUMN) or "").strip()
        if not mid or mid in out:
            continue
        try:
            pfm = parse_pfm(row.get(PFM_COLUMN, ""))
        except ValueError:
            pfm = None
        if pfm is None:
            continue
        name = str(row.get(MOTIF_NAME) or "").strip() or mid
        try:
            texts = [to_matrix_csv(pfm), to_meme(pfm, mid, name), to_jaspar(pfm, mid, name),
                     to_transfac(pfm, mid, name)]
        except ValueError:
            continue
        out[mid] = dict(counts=[[float(v) for v in pfm.counts[b]] for b in BASES],
                        files=dict(zip((f for f, _ in MATRIX_FORMATS), texts)))
    return out


def _brand_html():
    """Return the Lverage logo for the header, embedded so the page stays one file."""
    data = load_logo_bytes()
    if not data:
        return ""
    return ('<div class="lv-brand"><img alt="Lverage" src="data:image/jpeg;base64,'
            + base64.b64encode(data).decode("ascii") + '"></div>')


def _meta_line(bundle):
    """Return the one-line run summary shown under the title, as in the viewer."""
    md = bundle.metadata if isinstance(bundle.metadata, dict) else {}
    summary = md.get("summary") if isinstance(md.get("summary"), dict) else {}
    done, total = summary.get("genes_completed"), summary.get("genes_total")
    parts = []
    if total is not None:
        text = f"Completed: {done if done is not None else '?'}/{total} genes"
        if isinstance(done, int) and isinstance(total, int) and total > 0:
            text += f" ({100 * done / total:.0f}%)"
        parts.append(text)
        parts.append(f"Failed: {summary.get('genes_failed', 0)}")
    if md.get("completion") and md.get("completion") != "completed":
        parts.append(f"Status: {md['completion']}")
    parts.append(f"{len(bundle.full_rows):,} result rows")
    return " | ".join(parts)


def build_report(run_dir):
    """Return the standalone HTML report for one run folder.

    Parameters
    ----------
    run_dir : str or pathlib.Path
        An Lverage output folder with ``results_full.csv``.

    Returns
    -------
    str
        The complete HTML document.

    Raises
    ------
    BundleError
        If the folder cannot be read.
    ValueError
        If the run has no ``results_full.csv``.
    """
    bundle = load_bundle(run_dir)
    data = circos_data(bundle)
    if data is None:
        raise ValueError("The report needs results_full.csv, which this run does not have.")
    name = Path(run_dir).resolve().name   # the folder is the run's name, as in the viewer
    page = (COMPONENT_DIR / "index.html").read_text(encoding="utf-8")
    circos_js = (COMPONENT_DIR / "circos.js").read_text(encoding="utf-8")
    head, _, rest = page.partition("<body>")
    body, _, _ = rest.partition('<script src="bridge.js"></script>')
    head = head.replace("<title>Lverage circos</title>",
                        f"<title>{escape(name)} · Lverage report</title>")
    head = head.replace("</style>", REPORT_CSS + "</style>\n<script>" + THEME_JS + "</script>")
    intro = (f'<div class="lv-head">{_brand_html()}<div><h1>{escape(name)}</h1>'
             f'<p>{escape(_meta_line(bundle))}</p></div></div>\n'
             '<h2 class="lv-fig">Run Overview</h2>\n'
             '<p class="lv-cap">Query genes linked to their predicted JASPAR motifs. Left: query genes grouped by species (inferred from the gene-name '
             'prefix). Right: predicted JASPAR motifs grouped by motif class. Each ribbon links a '
             'gene to a motif through its best-supporting BLAST hit.</p>\n')
    table = ('<section id="lv-rows" aria-labelledby="lv-rows-title">\n'
             '<h2 id="lv-rows-title">Circos Selection Rows</h2>\n'
             '<p class="lv-hint" id="lv-hint">Click a gene, motif, group or ribbon on the plot to '
             'lock it: its result rows appear here. Lock several to combine them.</p>\n'
             '<div id="lv-body" hidden>\n'
             '<div class="lv-tools"><span id="lv-locked"></span>'
             '<label><input type="checkbox" id="lv-only-motif" checked> Only rows with a motif</label>'
             '<span class="lv-count" id="lv-count"></span>'
             '<button id="lv-csv" type="button">⬇ Download CSV</button>'
             '<button id="lv-xlsx" type="button">⬇ Download Excel</button></div>\n'
             '<div class="lv-split"><div>'
             '<div class="lv-wrap"><table class="lv" id="lv-table"></table></div>\n'
             '<button class="lv-more" id="lv-more" type="button" hidden></button>\n'
             '<div class="lv-cmp-bar"><button id="lv-compare-btn" class="lv-primary" type="button" '
             'disabled>Add to Comparison (0)</button>'
             '<button id="lv-tick-csv" type="button" disabled>⬇ Ticked CSV (0)</button>'
             '<button id="lv-tick-xlsx" type="button" disabled>⬇ Ticked Excel (0)</button>'
             '<button id="lv-untick" type="button" hidden>'
             'Untick All</button><span class="lv-count" id="lv-tick-note"></span></div></div>\n'
             '<aside class="lv-side" id="lv-side" aria-live="polite"></aside></div>\n'
             '</div>\n</section>\n'
             '<section id="lv-compare" aria-labelledby="lv-compare-title" hidden>\n'
             '<h2 id="lv-compare-title">Motif Comparison</h2>\n'
             '<div class="lv-cmp-bar" style="margin:0 0 10px"><button id="lv-compare-clear" '
             'type="button">Clear Comparison</button></div>\n'
             '<div id="lv-compare-body"></div>\n</section>\n'
             '<p class="lv-foot">Made by Lverage. The CSV and Excel downloads have every column of '
             'results_full.csv except the motif PFM; the Excel files also have each row\'s motif logo '
             'as a picture.</p>\n')
    # circos.js draws the plot; the table script then listens to it through lvEmit.
    scripts = ('<script type="application/json" id="lv-rows-data">'
               + _script_json(_row_data(bundle)) + '</script>\n'
               '<script>window.LV_DATA = ' + _script_json(data_json(data)) + ';</script>\n'
               '<script>' + circos_js + '</script>\n'
               '<script>' + REPORT_JS + '</script>\n')
    return head + "<body>\n" + intro + body + table + scripts + "</body>\n</html>\n"


def write_report(run_dir, path=None):
    """Build a run's HTML report and write it atomically.

    The page goes to a new temporary file in the target folder and is then moved
    into place, so a half-written report is never left and no fixed temporary name
    is shared between runs.

    Parameters
    ----------
    run_dir : str or pathlib.Path
        The Lverage output folder (``~`` is expanded).
    path : str or pathlib.Path, optional
        The file to write; defaults to ``<run_dir>/lverage_report.html``.

    Returns
    -------
    pathlib.Path
        The file written.

    Raises
    ------
    BundleError, ValueError
        As for ``build_report``.
    OSError
        If the folder cannot be written (read-only, no permission, disk full).
    """
    run_dir = Path(run_dir).expanduser()
    target = Path(path).expanduser() if path else run_dir / DEFAULT_NAME
    write_text_atomically(target, build_report(run_dir))
    return target


def refresh_report(run_dir, problems=None):
    """Rewrite a run's existing HTML report, say after a rename so it has the new title.

    Does nothing if the run has no report. Never raises: the report is a convenience
    and can always be written again with ``lverage-report``.

    Parameters
    ----------
    run_dir : str or pathlib.Path
        The run folder.
    problems : list of str, optional
        If given, a sentence for the user is appended when the report could not be
        rewritten (for example a read-only folder).

    Returns
    -------
    pathlib.Path or None
        The report path if it was rewritten.
    """
    path = Path(run_dir).expanduser() / DEFAULT_NAME
    if not path.is_file():
        return None
    try:
        return write_report(run_dir)
    except Exception as error:
        if problems is not None:
            problems.append(f"The HTML report was not updated: {error}. "
                            f"Run lverage-report {run_dir} to write it again.")
        return None


def main(argv=None):
    """Write the HTML report for a run folder (the ``lverage-report`` command).

    Parameters
    ----------
    argv : sequence of str, optional
        Command-line arguments; defaults to ``sys.argv[1:]``.

    Returns
    -------
    int
        0 on success, 1 if the report could not be written.
    """
    parser = argparse.ArgumentParser(
        prog="lverage-report",
        description="Write a run's interactive circos overview as one HTML file.")
    parser.add_argument("run_dir", help="Lverage output folder with results_full.csv (~ is expanded)")
    parser.add_argument("-o", "--output", default=None,
                        help=f"HTML file to write (default: <run_dir>/{DEFAULT_NAME})")
    args = parser.parse_args(argv)
    try:
        out = write_report(args.run_dir, args.output)
    except (BundleError, ValueError, OSError) as error:
        print(f"lverage-report: {error}", file=sys.stderr)
        return 1
    print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
