"""Write a run's circos overview as one standalone HTML file (no server needed).

The file holds the interactive circos plot and, below it, the result rows behind
whatever is locked on the plot, with sequence logos and a CSV download. It opens by
double-click in any modern browser and can be shared as a single file. This module
imports neither streamlit nor pandas.
"""

import argparse
from html import escape
import json
from pathlib import Path
import sys

from .bundle import BundleError, PFM_COLUMN, load_bundle, ordered_columns
from .circos import (
    GENE, MOTIF_CLASS, MOTIF_NAME, UNCLASSIFIED, circos_data, data_json, motif_classes)
from .overview import infer_species
from lverage.cli import RESULT_HEADERS

COMPONENT_DIR = Path(__file__).with_name("circos_component")
# The table shows the compact results.csv columns plus the E-value, as in the viewer;
# the CSV download keeps every column but the PFM.
TABLE_COLUMNS = tuple(c for c in RESULT_HEADERS if c != PFM_COLUMN) + ("BLAST E-value",)
SHORT_HEADERS = {"JASPAR Tool DBD Identity Ratio": "JASPAR IR",
                 "Global Alignment Identity Percent": "Global ID %"}
DEFAULT_NAME = "lverage_report.html"

REPORT_CSS = """
  body { background: var(--bg); }
  .lv-head { padding: 18px 22px 16px; margin: 12px 14px 4px; background: #A9A99A; border-radius: 12px; }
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
  var $ = function (id) { return document.getElementById(id); };
  var esc = function (t) { return String(t).replace(/[&<>"]/g, function (c) {
    return {"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"}[c]; }); };

  function cell(i, name) { var k = col[name]; return k === undefined ? "" : (R.rows[i][k] || ""); }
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
    var head = "<tr><th scope='col'>Logo</th>" + shown.map(function (c) {
      var s = c === sortCol ? (sortDir > 0 ? "ascending" : "descending") : "none";
      var label = (R.short && R.short[c]) || c;
      return "<th scope='col' data-col='" + esc(c) + "' aria-sort='" + s + "' title='" + esc(c) + " (click to sort)'>" + esc(label) + "</th>";
    }).join("") + "</tr>";
    var api = window.__circos, body = rows.slice(0, limit).map(function (i) {
      var mid = cell(i, "Motif Matrix ID");
      var logo = mid && api && api.logoSVG ? api.logoSVG(mid, 120, 34) : "";
      return "<tr data-i='" + i + "'" + (i === chosen ? " class='on'" : "") + "><td class='logo'>" + logo + "</td>" + shown.map(function (c) {
        var cls = c in NUM ? "num" : c === "BLAST Description" ? "desc" : "";
        var v = cell(i, c);
        return "<td class='" + cls + "'" + (cls === "desc" ? " title='" + esc(v) + "'" : "") + ">" + esc(v) + "</td>";
      }).join("") + "</tr>";
    }).join("");
    $("lv-table").innerHTML = "<thead>" + head + "</thead><tbody>" + body + "</tbody>";
    side(rows);
    var more = rows.length - limit;
    $("lv-more").hidden = more <= 0;
    $("lv-more").textContent = "Show " + Math.min(PAGE, more) + " more (" + more.toLocaleString() + " not shown)";
  }
  function side(rows) {
    if (chosen !== null && rows.indexOf(chosen) < 0) chosen = null;
    var el = $("lv-side"), api = window.__circos;
    if (chosen === null) {
      el.innerHTML = "<h3>Motif Logo</h3><p class='lv-sub'>Click a row to see its motif logo and matrix here.</p>";
      return;
    }
    var mid = cell(chosen, "Motif Matrix ID"), m = window.LV_DATA.matrices[mid];
    var title = esc(cell(chosen, "Gene")) + " · " + esc(cell(chosen, "BLAST Hit ID"));
    if (!mid || !m) {
      el.innerHTML = "<h3>" + title + "</h3><p class='lv-sub'>This row has no predicted motif.</p>";
      return;
    }
    var mat = "<table class='lv-mat'><thead><tr><th>Pos</th><th>A</th><th>C</th><th>G</th><th>T</th></tr></thead><tbody>" +
      m.p.map(function (c, k) {
        return "<tr><td>" + (k + 1) + "</td>" + c.map(function (v) { return "<td>" + v.toFixed(3) + "</td>"; }).join("") + "</tr>";
      }).join("") + "</tbody></table>";
    el.innerHTML = "<h3>Motif Logo</h3><p class='lv-name'><b>" + esc(mid) + " " + esc(m.name || "") + "</b></p>" +
      "<p class='lv-sub'>" + title + (cell(chosen, "Motif Class") ? " · " + esc(cell(chosen, "Motif Class")) : "") + "</p>" +
      "<div class='lv-big'>" + (api ? api.logoSVG(mid, "100%", 150) : "") +
      "<div class='lv-big-cap'><b>" + esc(mid) + "</b> · sequence logo, information content (bits)</div></div>" +
      "<div class='lv-save'><button type='button' data-fmt='png'>⬇ Logo PNG</button>" +
      "<button type='button' data-fmt='svg'>⬇ Logo SVG</button></div>" +
      "<h3 class='lv-h3b'>Motif Matrix</h3><p class='lv-sub'>Position probability matrix</p>" + mat;
    el.querySelectorAll("button[data-fmt]").forEach(function (b) {
      b.onclick = function () { if (api && api.saveLogo) api.saveLogo(mid, b.getAttribute("data-fmt")); };
    });
  }
  function csv() {
    var q = function (v) { v = String(v); return /[",\n\r]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; };
    var lines = [R.columns.map(q).join(",")];
    selected().forEach(function (i) { lines.push(R.rows[i].map(q).join(",")); });
    var blob = new Blob([lines.join("\n") + "\n"], {type: "text/csv"});
    var a = document.createElement("a");
    a.href = URL.createObjectURL(blob); a.download = "lverage_circos_selection.csv";
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 1000);
  }

  // The circos plot reports what is locked (and theme changes) through lvEmit.
  window.lvEmit = function (value) {
    if (value && value.theme) {
      try { localStorage.setItem("lverage-report-theme", value.theme); } catch (e) {}
    }
    var next = value && Array.isArray(value.pins) ? value.pins : [];
    if (JSON.stringify(next) !== JSON.stringify(pins)) { pins = next; limit = PAGE; }
    render();
  };
  $("lv-only-motif").onchange = function () { limit = PAGE; render(); };
  $("lv-more").onclick = function () { limit += PAGE; render(); };
  $("lv-csv").onclick = csv;
  $("lv-table").addEventListener("click", function (ev) {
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
    return text.replace("</", "<\\/").replace("<!--", "<\\!--")


def _row_data(bundle):
    """Return the rows for the table: columns, values, species and motif class per row."""
    columns = [c for c in ordered_columns(bundle.full_columns) if c != PFM_COLUMN]
    classes = motif_classes(bundle.full_rows)
    rows, species, row_classes = [], [], []
    for row in bundle.full_rows:
        rows.append([str(row.get(c) or "") for c in columns])
        species.append(infer_species(str(row.get(GENE) or "")))
        name = str(row.get(MOTIF_NAME) or "").strip()
        cls = str(row.get(MOTIF_CLASS) or "").strip()
        row_classes.append((cls or classes.get(name) or UNCLASSIFIED) if name else "")
    table = [c for c in ordered_columns(TABLE_COLUMNS) if c in columns]
    return dict(columns=columns, rows=rows, species=species, classes=row_classes,
                table=table, short=SHORT_HEADERS)


def _meta_line(bundle):
    """Return the one-line run summary shown under the title."""
    md = bundle.metadata if isinstance(bundle.metadata, dict) else {}
    summary = md.get("summary") if isinstance(md.get("summary"), dict) else {}
    parts = []
    if md.get("completion"):
        parts.append(f"Completion: {md['completion']}")
    if summary.get("genes_total") is not None:
        parts.append(f"Genes: {summary.get('genes_completed', '?')}/{summary['genes_total']} completed, "
                     f"{summary.get('genes_failed', 0)} failed")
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
    from lverage.run_naming import read_run_name

    bundle = load_bundle(run_dir)
    data = circos_data(bundle)
    if data is None:
        raise ValueError("The report needs results_full.csv, which this run does not have.")
    try:
        name = read_run_name(Path(run_dir).resolve())
    except Exception:  # A report without a run name is still useful.
        name = Path(run_dir).name
    page = (COMPONENT_DIR / "index.html").read_text(encoding="utf-8")
    circos_js = (COMPONENT_DIR / "circos.js").read_text(encoding="utf-8")
    head, _, rest = page.partition("<body>")
    body, _, _ = rest.partition('<script src="bridge.js"></script>')
    head = head.replace("<title>Lverage circos</title>",
                        f"<title>{escape(name)} · Lverage report</title>")
    head = head.replace("</style>", REPORT_CSS + "</style>\n<script>" + THEME_JS + "</script>")
    intro = (f'<div class="lv-head"><h1>{escape(name)}</h1><p>{escape(_meta_line(bundle))}</p></div>\n'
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
             '<button id="lv-csv" type="button">⬇ Download CSV</button></div>\n'
             '<div class="lv-split"><div>'
             '<div class="lv-wrap"><table class="lv" id="lv-table"></table></div>\n'
             '<button class="lv-more" id="lv-more" type="button" hidden></button></div>\n'
             '<aside class="lv-side" id="lv-side" aria-live="polite"></aside></div>\n'
             '</div>\n</section>\n'
             '<p class="lv-foot">Made by Lverage. The CSV download has every column of '
             'results_full.csv except the motif PFM.</p>\n')
    # circos.js draws the plot; the table script then listens to it through lvEmit.
    scripts = ('<script type="application/json" id="lv-rows-data">'
               + _script_json(_row_data(bundle)) + '</script>\n'
               '<script>window.LV_DATA = ' + _script_json(data_json(data)) + ';</script>\n'
               '<script>' + circos_js + '</script>\n'
               '<script>' + REPORT_JS + '</script>\n')
    return head + "<body>\n" + intro + body + table + scripts + "</body>\n</html>\n"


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
    parser.add_argument("run_dir", help="Lverage output folder with results_full.csv")
    parser.add_argument("-o", "--output", default=None,
                        help=f"HTML file to write (default: <run_dir>/{DEFAULT_NAME})")
    args = parser.parse_args(argv)
    out = Path(args.output) if args.output else Path(args.run_dir) / DEFAULT_NAME
    try:
        html = build_report(args.run_dir)
        out.write_text(html, encoding="utf-8")
    except (BundleError, ValueError, OSError) as error:
        print(f"lverage-report: {error}", file=sys.stderr)
        return 1
    print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
