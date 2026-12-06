"""The single page of the application (HTML + CSS + JavaScript, no external resources)."""

PAGE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>nartfem Strain Calculator</title>
<style>
:root{
  --bg:#f3f2ee; --surface:#fcfcfb; --line:#dddbd3; --line-soft:#ebe9e2;
  --ink:#0b0b0b; --ink2:#52514e; --ink3:#85837c;
  --s1:#2a78d6; --s2:#eb6834; --accent:#1c5cab; --bad:#b3261e; --warn:#8a5a00;
  --mono: ui-monospace, "SF Mono", Menlo, Consolas, "Liberation Mono", monospace;
}
*{box-sizing:border-box}
[hidden]{display:none!important}
html,body{height:100%}
body{margin:0;background:var(--bg);color:var(--ink);font:14px/1.45 -apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif}
header{display:flex;align-items:baseline;gap:14px;padding:12px 20px;border-bottom:1px solid var(--line);background:var(--surface)}
header h1{font-size:17px;margin:0;font-weight:650;letter-spacing:-.01em}
header .sub{color:var(--ink2);font-size:13px}
header .sp{flex:1}
main{display:grid;grid-template-columns:minmax(360px,38%) 1fr;gap:16px;padding:16px 20px;height:calc(100% - 50px)}
.col{display:flex;flex-direction:column;min-height:0;gap:12px}
.card{background:var(--surface);border:1px solid var(--line);border-radius:8px}
.card h2{font-size:12px;text-transform:uppercase;letter-spacing:.06em;color:var(--ink2);margin:0;font-weight:650}
.bar{display:flex;align-items:center;gap:8px;padding:10px 12px;border-bottom:1px solid var(--line-soft);flex-wrap:wrap}
button,select,.filebtn{font:inherit;font-size:13px;padding:6px 11px;border:1px solid var(--line);border-radius:6px;background:#fff;color:var(--ink);cursor:pointer}
button:hover,.filebtn:hover,select:hover{border-color:#b9b6ab}
button:focus-visible,select:focus-visible,textarea:focus-visible{outline:2px solid var(--s1);outline-offset:1px}
button.primary{background:var(--accent);border-color:var(--accent);color:#fff;font-weight:600;padding:6px 18px}
button.primary:hover{background:#184f95}
button:disabled{opacity:.45;cursor:default}
button.link{border:0;background:none;color:var(--accent);padding:2px 4px}
.seg{display:inline-flex;border:1px solid var(--line);border-radius:6px;overflow:hidden}
.seg button{border:0;border-left:1px solid var(--line);border-radius:0;padding:6px 12px;background:#fff;color:var(--ink2)}
.seg button:first-child{border-left:0}
.seg button.on{background:var(--accent);color:#fff;font-weight:600}
.seg button:hover:not(.on){background:#eef1f5}
.tabs{display:flex;gap:2px;border-bottom:1px solid var(--line)}
.tabs button{border:0;background:none;border-bottom:2px solid transparent;border-radius:0;padding:8px 16px;color:var(--ink2);font-weight:500;font-size:13.5px}
.tabs button.on{color:var(--ink);border-bottom-color:var(--accent);font-weight:650}
.tabs button:hover:not(.on){color:var(--ink)}
#layerTable td:first-child,#layerTable th:first-child,#layerTable td:nth-child(2),#layerTable th:nth-child(2){text-align:left}
#layerTable .mono{font-family:var(--mono);font-size:12px}
.legend i.dash{width:16px;height:0;border-top:2.4px dashed currentColor;background:none;border-radius:0}
#editorCard{flex:1;display:flex;flex-direction:column;min-height:260px}
textarea{flex:1;width:100%;border:0;resize:none;padding:12px 14px;font:12.5px/1.5 var(--mono);background:transparent;color:var(--ink);tab-size:2;white-space:pre;overflow:auto;border-radius:0 0 8px 8px}
#msg{padding:8px 12px;font-size:13px;border-top:1px solid var(--line-soft);display:none}
#msg.err{display:block;color:var(--bad);background:#fdf1ef}
#msg.ok{display:block;color:var(--ink2)}
#logCard{height:170px;display:flex;flex-direction:column}
#log{flex:1;overflow:auto;margin:0;padding:8px 12px;font:12px/1.45 var(--mono);color:var(--ink2);white-space:pre-wrap}
#right{overflow:auto;padding-right:4px}
.tiles{display:grid;grid-template-columns:repeat(4,1fr);gap:10px}
.tile{padding:12px 14px}
.tile .k{font-size:12px;color:var(--ink2)}
.tile .v{font-size:25px;font-weight:650;letter-spacing:-.02em;margin-top:2px;font-variant-numeric:tabular-nums}
.tile .v small{font-size:12px;font-weight:500;color:var(--ink2);margin-left:4px;letter-spacing:0}
.tile .n{font-size:12px;color:var(--ink3);margin-top:2px}
.tile .cmp{font-size:13px;color:var(--ink2);margin-top:3px;font-variant-numeric:tabular-nums}
.tile .cmp .d{color:var(--ink3)}
.tile.main{border-color:#b9cde8}
.pad{padding:12px 14px}
.meta{font-size:13px;color:var(--ink2)}
.meta b{color:var(--ink);font-weight:600}
.flag{color:var(--warn);font-weight:600}
table{border-collapse:collapse;width:100%;font-size:13px;font-variant-numeric:tabular-nums}
th,td{padding:5px 10px;text-align:right;border-bottom:1px solid var(--line-soft);white-space:nowrap}
th{white-space:normal;max-width:92px;vertical-align:bottom;font-weight:600;color:var(--ink2);font-size:12px;position:sticky;top:0;background:var(--surface)}
tbody tr{cursor:pointer}
tbody tr:hover{background:#f2f5fa}
tbody tr.sel{background:#e6eefa}
.tablewrap{max-height:260px;overflow:auto}
.chart{position:relative}
.chart svg{display:block;width:100%;height:auto}
.legend{display:flex;gap:16px;font-size:12.5px;color:var(--ink2);padding:0 14px 4px}
.legend i{display:inline-block;width:14px;height:3px;border-radius:2px;margin-right:6px;vertical-align:middle}
.tip{position:absolute;pointer-events:none;background:#fff;border:1px solid var(--line);border-radius:6px;padding:6px 9px;font-size:12px;box-shadow:0 2px 8px rgba(0,0,0,.08);display:none;white-space:nowrap;font-variant-numeric:tabular-nums}
.tip i{display:inline-block;width:8px;height:8px;border-radius:50%;margin-right:5px}
#empty{color:var(--ink2);padding:40px 20px;text-align:center}
#prog{height:3px;background:var(--line-soft);border-radius:2px;overflow:hidden;flex:1;min-width:60px;visibility:hidden}
#prog div{height:100%;width:0;background:var(--s1);transition:width .2s}
details{font-size:13px;color:var(--ink2)}
details summary{cursor:pointer;color:var(--accent)}
details pre{font:12px/1.5 var(--mono);background:#f6f5f1;border:1px solid var(--line-soft);border-radius:6px;padding:10px;overflow:auto;color:var(--ink)}
details td,details th{text-align:left;white-space:normal;vertical-align:top}
.srcbar{display:flex;align-items:center;gap:8px;padding:7px 12px;border-bottom:1px solid var(--line-soft);background:#faf9f6;font-size:12.5px;color:var(--ink2);min-width:0}
.srcbar #srcLabel{overflow:hidden;text-overflow:ellipsis;white-space:nowrap;color:var(--ink);font-weight:600}
.srcbar .tag{flex:none;font-size:10.5px;text-transform:uppercase;letter-spacing:.05em;color:var(--ink3);border:1px solid var(--line);border-radius:4px;padding:1px 6px;background:#fff}
.srcbar .tag.file{color:var(--accent);border-color:#b9cde8}
.srcbar .tag.example{color:#2e6a3a;border-color:#bcd9c3}
.srcbar .edited{flex:none;color:var(--warn);font-weight:600}
@media (max-width:1000px){main{grid-template-columns:1fr;height:auto}.tiles{grid-template-columns:repeat(2,1fr)}#right{overflow:visible}}
</style>
</head>
<body>
<header>
  <h1>nartfem Strain Calculator</h1>
  <span class="sub">critical pavement strains for single, dual and wide-base tire loads</span>
  <span class="sp"></span>
  <span class="sub" id="ver"></span>
  <button id="quit" title="Close the application">Quit</button>
</header>
<main>
  <div class="col">
    <div class="card" id="editorCard">
      <div class="bar">
        <h2>Input</h2><span style="flex:1"></span>
        <select id="examples" aria-label="Load a built-in example"><option value="">Examples&hellip;</option></select>
        <label class="filebtn">Open file&hellip;<input type="file" id="file" accept=".json,.txt" hidden></label>
        <button id="save" title="Download this input as a .json file">Save</button>
      </div>
      <div class="srcbar">
        <span class="tag" id="srcTag">new</span>
        <span id="srcLabel" title="What is loaded in the editor">No input loaded yet</span>
        <span id="srcEdited" class="edited" hidden>&middot; edited</span>
        <span style="flex:1"></span>
        <button class="link" id="revert" title="Reload the original, discarding edits" hidden>Revert</button>
      </div>
      <textarea id="input" spellcheck="false" aria-label="Model input (JSON)"></textarea>
      <div id="msg"></div>
      <div class="bar" style="border-top:1px solid var(--line-soft);border-bottom:0">
        <button class="primary" id="run">Run</button>
        <button id="stop" disabled>Stop</button>
        <span class="seg" id="engSeg" role="group" aria-label="Engine" title="Which solver to run">
          <button data-eng="nartfem" class="on">nartfem</button><button data-eng="matlea">MatLEA</button><button data-eng="both">Both</button>
        </span>
        <div id="prog"><div></div></div>
        <span class="meta" id="progText"></span>
      </div>
    </div>
    <div class="card" id="logCard">
      <div class="bar"><h2>Log</h2></div>
      <pre id="log"></pre>
    </div>
    <details>
      <summary>Input reference</summary>
      <table>
        <tr><th>load type</th><th>entries</th></tr>
        <tr><td>single</td><td><code>pressure_psi</code>, <code>radius_in</code> (or <code>load_lb</code>)</td></tr>
        <tr><td>dual</td><td><code>pressure_psi</code>, <code>radius_in</code> (or <code>load_lb</code> per tire), <code>spacing_in</code> (center to center)</td></tr>
        <tr><td>footprint</td><td><code>rib_width_in</code>, <code>rib_lengths_in</code> [..], <code>rib_pressures_psi</code> [..], <code>groove_width_in</code>, <code>n_tires</code> (1 wide-base, 2 dual), <code>tire_spacing_in</code></td></tr>
        <tr><td>circles</td><td><code>circles</code>: list of <code>x_in</code>, <code>y_in</code>, <code>radius_in</code>, <code>pressure_psi</code></td></tr>
      </table>
      <p>Layers are listed top to bottom; the last one is the subgrade (no thickness). Layer types: <code>elastic</code> (<code>E_psi</code>),
      <code>universal</code> (<code>k</code>: [k1, k2, k3]), <code>ktheta</code> (<code>k</code>: [k1_psi, k2]), <code>elastic_depth</code> (<code>E_table</code>).
      Units: in, psi, lb, pcf. x is across the lane, y is the direction of travel. Tension is positive.</p>
      <p>Batch runs: add a block such as</p>
      <pre>"sweep": { "AC.thickness_in": [3, 5, 7], "AC.E_psi": [200000, 400000] }</pre>
      <p>Every combination is run. Keys are <code>layer name.entry</code> or <code>load.entry</code>.
      The tensile strain is taken at the bottom of the top layer(s) named AC / HMA / asphalt; to choose another layer add
      <code>"output": {"asphalt_bottom_layer": 2}</code>.</p>
      <p><b>Engine</b> (next to Run): <code>nartfem</code> is the finite-element solver (handles stress-dependent
      <code>universal</code> / <code>ktheta</code> layers). <code>MatLEA</code> is layered elastic theory and needs a constant
      <code>E_psi</code> per layer. <code>Both</code> runs the two and overlays them (MatLEA dashed) with the % difference.
      MatLEA is skipped for a case it cannot do (a stress-dependent layer, or a very small loaded circle under thick/deep layers).</p>
      <p>The <b>Structure &amp; mesh</b> tab shows the layer inputs, a cross-section of the pavement, and (for nartfem) the finite-element mesh.</p>
    </details>
  </div>

  <div class="col" id="right">
    <div class="card" id="empty">Paste or open a model, then press <b>Run</b>.<br>Use <b>Examples</b> to start from a working input.</div>
    <div id="results" hidden>
      <div class="col">
        <div class="card pad meta" id="caseMeta"></div>
        <div class="tabs" id="tabbar">
          <button data-tab="results" class="on">Results</button>
          <button data-tab="structure">Structure &amp; mesh</button>
        </div>
        <div id="tab-results" class="col">
          <div class="card pad" id="sweepCard" hidden>
            <div style="display:flex;align-items:center;gap:8px;margin-bottom:8px">
              <h2>Batch results (microstrain)</h2><span style="flex:1"></span>
              <button id="copyTable">Copy table</button><button id="csvTable">Download CSV</button>
            </div>
            <div class="tablewrap"><table id="sweepTable"></table></div>
            <div class="meta" style="margin-top:6px">Click a row to see its details below.</div>
          </div>
          <div class="tiles" id="tiles"></div>
          <div class="card">
            <div class="pad" style="padding-bottom:4px;display:flex;align-items:center;gap:8px">
              <h2 id="t1"></h2><span style="flex:1"></span><button id="csvProfile">Download profile CSV</button></div>
            <div class="legend" id="c1legend"></div>
            <div class="chart" id="c1"></div>
          </div>
          <div class="card">
            <div class="pad" style="padding-bottom:4px"><h2 id="t2"></h2></div>
            <div class="legend" id="c2legend"></div>
            <div class="chart" id="c2"></div>
          </div>
          <div class="card">
            <div class="pad" style="padding-bottom:4px;display:flex;align-items:center;gap:8px">
              <h2>Contact area (plan view)</h2><span style="flex:1"></span>
              <button id="copyCircles" title="Copy these circles as a &quot;circles&quot; load block you can paste back and edit">Copy circles (JSON)</button></div>
            <div class="chart" id="c3"></div>
          </div>
        </div>
        <div id="tab-structure" class="col" hidden>
          <div class="card pad">
            <h2 style="margin-bottom:8px">Layer inputs</h2>
            <div class="tablewrap"><table id="layerTable"></table></div>
          </div>
          <div class="card">
            <div class="pad" style="padding-bottom:4px"><h2>Pavement cross-section</h2></div>
            <div class="chart" id="sectionChart"></div>
          </div>
          <div class="card">
            <div class="pad" style="padding-bottom:4px"><h2 id="meshTitle">Finite-element mesh (nartfem)</h2></div>
            <div class="chart" id="meshChart"></div>
          </div>
        </div>
      </div>
    </div>
  </div>
</main>
<script>
"use strict";
const $ = id => document.getElementById(id);
const fmt = (v, d=1) => (v === null || v === undefined || !isFinite(v)) ? "–" : Number(v).toLocaleString("en-US", {minimumFractionDigits:d, maximumFractionDigits:d});
const sgn = (v, d=1) => (v > 0 ? "+" : v < 0 ? "−" : "") + fmt(Math.abs(v), d);
let RESULT = null, SEL = 0, EXAMPLES = [], logCount = 0, timer = null;

async function api(path, body){
  const r = await fetch(path, body === undefined ? {} : {method:"POST", headers:{"Content-Type":"application/json"}, body:JSON.stringify(body)});
  return r.json();
}
function setMsg(text, cls){ const m = $("msg"); m.textContent = text || ""; m.className = text ? cls : ""; }
function download(name, text, type){
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([text], {type: type || "text/plain"}));
  a.download = name; document.body.appendChild(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 2000);
}
function pretty(obj){
  // JSON with short numeric lists kept on one line
  let s = JSON.stringify(obj, null, 2);
  return s.replace(/\[\s*((?:-?[\d.eE+]+,\s*)*-?[\d.eE+]+)\s*\]/g, (m, inner) => "[" + inner.replace(/\s+/g, " ") + "]");
}

// ---------------------------------------------------------------- input + source tracking
// SRC tracks what is currently loaded so the source bar can show it and the "edited" marker.
let SRC = {kind: "none", name: "No input loaded yet", text: ""};
function loadInto(text, kind, name, exId){
  $("input").value = text;
  SRC = {kind: kind, name: name, text: text};
  $("examples").value = (kind === "example" && exId !== undefined) ? exId : "";   // dropdown shows the example, else blank
  renderSrc();
}
function renderSrc(){
  const tag = $("srcTag"), lab = $("srcLabel");
  const kinds = {example: ["example", "Example"], file: ["file", "File"], draft: ["", "Draft"], none: ["", "New"]};
  const [cls, word] = kinds[SRC.kind] || ["", "New"];
  tag.className = "tag" + (cls ? " " + cls : ""); tag.textContent = word;
  lab.textContent = SRC.name;
  const edited = SRC.kind !== "none" && $("input").value !== SRC.text;
  $("srcEdited").hidden = !edited;
  $("revert").hidden = !(edited && (SRC.kind === "example" || SRC.kind === "file"));
}
api("/api/examples").then(d => {
  EXAMPLES = d.examples; $("ver").textContent = "version " + d.version;
  for (const e of EXAMPLES){ const o = document.createElement("option"); o.value = e.id; o.textContent = e.label; $("examples").appendChild(o); }
  const saved = (() => { try { return localStorage.getItem("nartfem_input"); } catch(e){ return null; } })();
  if (saved){ loadInto(saved, "draft", "Unsaved draft (restored)"); }
  else { loadInto(pretty(EXAMPLES[0].data), "example", EXAMPLES[0].label, EXAMPLES[0].id); }
});
$("examples").onchange = e => {
  const ex = EXAMPLES.find(x => x.id === e.target.value);
  if (ex){ loadInto(pretty(ex.data), "example", ex.label, ex.id); setMsg("Loaded example: " + ex.label, "ok"); }
};
$("file").onchange = e => {
  const f = e.target.files[0]; if (!f) return;
  const rd = new FileReader();
  rd.onload = () => { loadInto(rd.result, "file", f.name); setMsg("Opened file: " + f.name, "ok"); };
  rd.readAsText(f); e.target.value = "";                      // allow re-opening the same file later
};
$("revert").onclick = () => { $("input").value = SRC.text; renderSrc(); setMsg("Reverted to " + SRC.name, "ok"); };
$("save").onclick = () => {
  let name = "model";
  try { name = (JSON.parse($("input").value).name || "model").replace(/[^\w\-]+/g, "_").slice(0, 60); } catch(e){}
  download(name + ".json", $("input").value, "application/json");
  SRC = {kind: "file", name: name + ".json", text: $("input").value};   // now the editor matches a saved file
  renderSrc();
};
$("input").addEventListener("input", renderSrc);               // toggle the "edited" marker as the user types
$("input").addEventListener("keydown", e => {
  if (e.key === "Tab"){ e.preventDefault(); const t = e.target, s = t.selectionStart; t.setRangeText("  ", s, t.selectionEnd, "end"); }
  if ((e.ctrlKey || e.metaKey) && e.key === "Enter") $("run").click();
});

// ---------------------------------------------------------------- engine selector
let ENGINE = (() => { try { return localStorage.getItem("nartfem_engine") || "nartfem"; } catch(e){ return "nartfem"; } })();
function paintEng(){ $("engSeg").querySelectorAll("button").forEach(b => b.classList.toggle("on", b.dataset.eng === ENGINE)); }
$("engSeg").querySelectorAll("button").forEach(b => b.onclick = () => {
  ENGINE = b.dataset.eng; paintEng();
  try { localStorage.setItem("nartfem_engine", ENGINE); } catch(e){}
});
paintEng();
const engineList = () => ENGINE === "both" ? ["nartfem", "matlea"] : [ENGINE];

// ---------------------------------------------------------------- tabs
let TAB = "results";
$("tabbar").querySelectorAll("button").forEach(b => b.onclick = () => {
  TAB = b.dataset.tab;
  $("tabbar").querySelectorAll("button").forEach(x => x.classList.toggle("on", x.dataset.tab === TAB));
  $("tab-results").hidden = TAB !== "results";
  $("tab-structure").hidden = TAB !== "structure";
});

// ---------------------------------------------------------------- run
$("run").onclick = async () => {
  setMsg("");
  try { localStorage.setItem("nartfem_input", $("input").value); } catch(e){}
  $("run").disabled = true;
  let r;
  try { r = await api("/api/run", {text: $("input").value, engines: engineList()}); }
  catch(e){ r = {ok:false, error:"The application is not responding. Start it again."}; }
  if (!r.ok){ $("run").disabled = false; setMsg(r.error, "err"); return; }
  $("log").textContent = ""; logCount = 0;
  $("run").disabled = true; $("stop").disabled = false;
  $("prog").style.visibility = "visible"; $("prog").firstElementChild.style.width = "2%";
  $("progText").textContent = r.total > 1 ? "0 of " + r.total : "running…";
  timer = setInterval(poll, 350);
};
$("stop").onclick = () => api("/api/stop", {});
async function poll(){
  let s;
  try { s = await api("/api/job?since=" + logCount); } catch(e){ return; }
  if (s.log.length){ const L = $("log"); L.textContent += s.log.join("\n") + "\n"; L.scrollTop = L.scrollHeight; logCount = s.n_log; }
  if (s.total > 1){ $("prog").firstElementChild.style.width = (100 * s.done / s.total) + "%"; $("progText").textContent = s.done + " of " + s.total; }
  if (!s.running){
    clearInterval(timer); timer = null;
    $("run").disabled = false; $("stop").disabled = true; $("prog").style.visibility = "hidden";
    $("progText").textContent = "";
    if (s.error){ setMsg(s.error, "err"); return; }
    if (s.result && s.result.cases.length){
      RESULT = s.result; SEL = 0; render();
      setMsg("Finished " + RESULT.cases.length + (RESULT.cases.length > 1 ? " cases" : " case") + " in " + fmt(s.elapsed, 1) + " s.", "ok");
    }
  }
}
setInterval(() => { fetch("/api/ping", {method:"POST", body:"{}"}).catch(() => {}); }, 20000);
$("quit").onclick = async () => {
  await api("/api/quit", {});
  document.body.innerHTML = '<div style="padding:60px;text-align:center;color:#52514e">The application has been closed. You can close this page.</div>';
};

// ---------------------------------------------------------------- results
const ENGMETA = {nartfem: {label: "nartfem", dash: false}, matlea: {label: "MatLEA", dash: true}};
const QCOL = {xx: "var(--s1)", yy: "var(--s2)", zz: "var(--s1)"};
// engines that actually produced numbers for a given case, in RESULT.engines order
const shownEngines = cs => RESULT.engines.filter(e => cs.engines[e] && cs.engines[e].critical);
const pdiff = (v, base) => (v == null || base == null || base === 0) ? null : 100 * (v - base) / Math.abs(base);

function tableRows(){
  const keys = RESULT.sweep_keys, engs = RESULT.engines, both = engs.length > 1;
  const head = keys.slice();
  for (const e of engs){ head.push(ENGMETA[e].label + " tensile"); head.push(ENGMETA[e].label + " εzz subg"); }
  if (both) head.push("Δ εzz %");
  const rows = RESULT.rows.map(r => {
    const row = keys.map(k => r[k]);
    for (const e of engs){ row.push(r[e + "_eps_h_max"]); row.push(r[e + "_eps_zz_subgrade"]); }
    if (both) row.push(pdiff(r["matlea_eps_zz_subgrade"], r["nartfem_eps_zz_subgrade"]));
    return row;
  });
  return [head].concat(rows);
}
function render(){
  $("empty").hidden = true; $("results").hidden = false;
  const multi = RESULT.cases.length > 1;
  $("sweepCard").hidden = !multi;
  if (multi){
    const T = tableRows(), nk = RESULT.sweep_keys.length;
    let h = "<thead><tr>" + T[0].map(x => "<th>" + x + "</th>").join("") + "</tr></thead><tbody>";
    T.slice(1).forEach((r, i) => { h += '<tr data-i="' + i + '"' + (i === SEL ? ' class="sel"' : "") + ">" +
      r.map((x, j) => "<td>" + (j >= nk ? (x == null ? "–" : fmt(x, 1)) : x) + "</td>").join("") + "</tr>"; });
    $("sweepTable").innerHTML = h + "</tbody>";
    $("sweepTable").querySelectorAll("tbody tr").forEach(tr => tr.onclick = () => { SEL = +tr.dataset.i; render(); });
  }
  const r = RESULT.cases[SEL];
  const engs = shownEngines(r);
  const skipped = RESULT.engines.filter(e => r.engines[e] && r.engines[e].skipped);
  const crit = e => r.engines[e].critical;
  const base = engs[0];                                            // first engine = reference for Δ

  // ---- metadata
  const lab = Object.entries(r.label || {}).map(([k, v]) => k + " = " + v).join(", ");
  const struct = r.layers.map(L => L.name + (L.thickness_in ? " " + fmt(L.thickness_in, 2).replace(/\.?0+$/, "") + " in" : "")).join(" / ");
  let meta = "<b>" + (r.name || "Model") + "</b>" + (lab ? " &nbsp;·&nbsp; " + lab : "") + "<br>" + struct +
    " &nbsp;·&nbsp; load " + fmt(r.total_load_lb, 0) + " lb on " + r.n_circles + (r.n_circles > 1 ? " circles" : " circle");
  for (const e of engs){
    const info = r.engines[e].info;
    meta += "<br><b>" + ENGMETA[e].label + ":</b> " + info.method;
    if (r.engines[e].nonlinear){
      meta += info.converged ? " · converged in " + info.iterations + " iterations"
                             : ' · <span class="flag">not converged after ' + info.iterations + " iterations (see log)</span>";
    }
  }
  for (const e of skipped) meta += '<br><span class="flag">' + ENGMETA[e].label + " skipped:</span> " + r.engines[e].skipped;
  $("caseMeta").innerHTML = meta;

  // ---- tiles (one engine: single number; both: reference big + others with Δ)
  const loc = p => "at x = " + fmt(p.x_in, 2) + ", y = " + fmt(p.y_in, 2) + " in";
  const stack = vals => vals.map((o, i) => i === 0
      ? '<div class="v">' + sgn(o.v) + '<small>με</small></div>'
      : '<div class="cmp">' + ENGMETA[o.eng].label + " " + sgn(o.v) + (o.d == null ? "" : ' <span class="d">(Δ ' + sgn(o.d, 1) + "%)</span>") + "</div>").join("");
  const tile = (k, pick, n, main) => {
    const vals = engs.map(e => ({eng: e, v: pick(crit(e)).value, d: null}));
    for (let i = 1; i < vals.length; i++) vals[i].d = pdiff(vals[i].v, vals[0].v);
    return '<div class="card tile' + (main ? " main" : "") + '"><div class="k">' + k + "</div>" + stack(vals) + '<div class="n">' + n + "</div></div>";
  };
  const dirNote = c => crit(base).eps_h_direction;
  $("tiles").innerHTML =
    tile("Max tensile strain, asphalt bottom", c => c.eps_h_max, crit(base).eps_h_direction + " · depth " + fmt(r.z_tensile_in, 2) + " in", true) +
    tile("Vertical strain, top of subgrade", c => c.eps_zz_subgrade, "compressive · depth " + fmt(r.z_subgrade_in, 2) + " in", true) +
    tile("εxx max (transverse)", c => c.eps_xx_max, loc(crit(base).eps_xx_max)) +
    tile("εyy max (longitudinal)", c => c.eps_yy_max, loc(crit(base).eps_yy_max));

  // ---- charts: overlay engines (color = quantity, dashed = MatLEA)
  const pr0 = r.engines[base].profile;
  $("t1").textContent = "Horizontal strain at the asphalt bottom, along x at y = " + fmt(pr0.y_tensile_in, 2) + " in (microstrain)";
  $("t2").textContent = "Vertical strain at the top of the subgrade, along x at y = " + fmt(pr0.y_subgrade_in, 2) + " in (microstrain)";
  const xr = xRange(r, pr0);
  const s1 = [], s2 = [];
  for (const e of engs){
    const p = r.engines[e].profile, d = ENGMETA[e].dash, suf = engs.length > 1 ? " (" + ENGMETA[e].label + ")" : "";
    s1.push({name: "εxx" + suf, color: QCOL.xx, dash: d, y: p.eps_xx});
    s1.push({name: "εyy" + suf, color: QCOL.yy, dash: d, y: p.eps_yy});
    s2.push({name: "εzz" + suf, color: QCOL.zz, dash: d, y: p.eps_zz});
  }
  legend($("c1legend"), s1); legend($("c2legend"), s2);
  lineChart($("c1"), pr0.x_in, s1, xr, r.circles);
  lineChart($("c2"), pr0.x_in, s2, xr, r.circles);
  planView($("c3"), r.circles, xr);
  renderStructure(r);
}

// ---------------------------------------------------------------- structure & mesh tab
const LAYER_COLS = ["#f4e3b2", "#cfe3c6", "#c9d6e8", "#e8cfd6", "#e3d9c0", "#d6e8e4"];
const layerFill = i => LAYER_COLS[i % LAYER_COLS.length];
function modulusText(L){
  if (L.k) return "k = [" + L.k.map(v => fmt(v, 2).replace(/\.?0+$/, "")).join(", ") + "]";
  return L.E_psi == null ? "–" : fmt(L.E_psi, 0) + " psi";
}
function renderStructure(r){
  // ---- layer inputs table
  const nl = r.layers.length;
  const anyNonlin = r.layers.some(L => L.k);
  const head = ["Layer", "Type", "Thickness (in)", "Modulus", "ν", "Unit wt (pcf)"].concat(anyNonlin ? ["Mr floor", "K0", "resid (psi)"] : []);
  let h = "<thead><tr>" + head.map(x => "<th>" + x + "</th>").join("") + "</tr></thead><tbody>";
  r.layers.forEach((L, i) => {
    const cells = [L.name, L.type,
      (i === nl - 1 ? "— (half-space)" : fmt(L.thickness_in, 2).replace(/\.?0+$/, "")),
      '<span class="mono">' + modulusText(L) + "</span>",
      fmt(L.nu, 3).replace(/0+$/, "").replace(/\.$/, ".0"), fmt(L.unit_weight_pcf, 0)];
    if (anyNonlin) cells.push(L.Mr_min_psi == null ? "" : fmt(L.Mr_min_psi, 0), L.k ? fmt(L.K0, 2) : "", L.residual_psi == null ? "" : fmt(L.residual_psi, 1));
    h += "<tr>" + cells.map(c => "<td>" + c + "</td>").join("") + "</tr>";
  });
  $("layerTable").innerHTML = h + "</tbody>";

  sectionChart($("sectionChart"), r);

  // ---- mesh (nartfem only)
  const mesh = (r.engines.nartfem && r.engines.nartfem.info) ? r.engines.nartfem.info.mesh : null;
  if (mesh){
    $("meshTitle").textContent = "Finite-element mesh (nartfem) — " + fmt(mesh.n_nodes, 0) + " nodes, " + fmt(mesh.n_elements, 0) + " elements";
    meshChart($("meshChart"), r, mesh);
  } else {
    $("meshTitle").textContent = "Finite-element mesh (nartfem)";
    $("meshChart").innerHTML = '<div class="meta" style="padding:16px 14px">The mesh is a nartfem concept. Choose <b>nartfem</b> or <b>Both</b> as the engine to see it — MatLEA is a closed-form layered-elastic solution with no mesh.</div>';
  }
}
function depthLayout(r){
  // cumulative depths of interfaces + a subgrade band to show
  const th = r.layers.slice(0, -1).map(L => L.thickness_in);
  const tops = [0]; for (const t of th) tops.push(tops[tops.length - 1] + t);
  const Hs = tops[tops.length - 1];                                // structural thickness
  const sgShow = Math.max(0.35 * Hs, 4);                           // subgrade band drawn
  return {tops, Hs, Dshow: Hs + sgShow};
}
function sectionChart(el, r){
  const {tops, Hs, Dshow} = depthLayout(r);
  const H = 352, MT = 26, MB = 10, bandL = 150, bandR = W - 150;
  const sy = z => MT + z / Dshow * (H - MT - MB);
  let g = "";
  // layer bands
  r.layers.forEach((L, i) => {
    const z0 = tops[i], z1 = (i < r.layers.length - 1) ? tops[i + 1] : Dshow;
    g += '<rect x="' + bandL + '" y="' + sy(z0).toFixed(1) + '" width="' + (bandR - bandL) + '" height="' + (sy(z1) - sy(z0)).toFixed(1) + '" fill="' + layerFill(i) + '" stroke="#b7b4ab" stroke-width="1"/>';
    const yc = (sy(z0) + sy(z1)) / 2;
    const thk = (i < r.layers.length - 1) ? fmt(L.thickness_in, 2).replace(/\.?0+$/, "") + " in" : "half-space";
    g += '<text x="' + (bandL + 12) + '" y="' + (yc - 3) + '" font-size="13" font-weight="600" fill="#0b0b0b">' + L.name + "</text>";
    g += '<text x="' + (bandL + 12) + '" y="' + (yc + 14) + '" font-size="11.5" fill="#52514e">' + thk + " · " + modulusText(L) + " · ν " + fmt(L.nu, 2) + "</text>";
  });
  // depth axis (left) at interfaces
  g += '<line x1="' + bandL + '" x2="' + bandL + '" y1="' + sy(0) + '" y2="' + sy(Dshow) + '" stroke="#85837c"/>';
  for (const z of tops){
    g += '<line x1="' + (bandL - 5) + '" x2="' + bandL + '" y1="' + sy(z) + '" y2="' + sy(z) + '" stroke="#85837c"/>';
    g += '<text x="' + (bandL - 8) + '" y="' + (sy(z) + 4) + '" text-anchor="end" font-size="11.5" fill="#52514e">' + fmt(z, 1) + "</text>";
  }
  g += '<text x="' + (bandL - 8) + '" y="' + (sy(Dshow) - 4) + '" text-anchor="end" font-size="11" fill="#85837c">depth (in)</text>';
  // load at the surface (merged contact extent), centered over the bands
  const ext = contactExtents(r.circles);
  const lo = Math.min(...ext.map(e => e[0])), hi = Math.max(...ext.map(e => e[1])), wspan = Math.max(hi - lo, 1);
  const cx = (bandL + bandR) / 2, kx = Math.min((bandR - bandL) * 0.5 / (wspan), 18);
  for (const e of ext) g += '<rect x="' + (cx + (e[0] - (lo + hi) / 2) * kx).toFixed(1) + '" y="' + (sy(0) - 7) + '" width="' + ((e[1] - e[0]) * kx).toFixed(1) + '" height="7" fill="#b3261e"/>';
  g += '<text x="' + cx + '" y="' + (sy(0) - 11) + '" text-anchor="middle" font-size="11.5" fill="#b3261e">load</text>';
  // critical planes
  const zt = r.z_tensile_in, zc = r.z_subgrade_in;
  g += '<line x1="' + bandR + '" x2="' + (bandR + 24) + '" y1="' + sy(zt) + '" y2="' + sy(zt) + '" stroke="#2a78d6" stroke-dasharray="4 3"/>';
  g += '<text x="' + (bandR + 28) + '" y="' + (sy(zt) + 4) + '" font-size="11.5" fill="#2a78d6">ε tensile</text>';
  g += '<line x1="' + bandR + '" x2="' + (bandR + 24) + '" y1="' + sy(zc) + '" y2="' + sy(zc) + '" stroke="#eb6834" stroke-dasharray="4 3"/>';
  g += '<text x="' + (bandR + 28) + '" y="' + (sy(zc) + 4) + '" font-size="11.5" fill="#eb6834">ε subgrade</text>';
  el.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" role="img">' + g + "</svg>";
}
function meshChart(el, r, mesh){
  const {Hs} = depthLayout(r);
  const a = mesh.radius_in;
  const rmax = Math.min(mesh.width, Math.max(6 * a, 1.2 * (Math.max(...r.circles.map(c => c[0] + c[2])))));
  const zmax = Math.min(mesh.depth, 1.35 * Hs);
  const H = 314, MT = 24, MB = 30, ML2 = 46, MR2 = 12;
  const sx = x => ML2 + x / rmax * (W - ML2 - MR2), sy = z => MT + z / zmax * (H - MT - MB);
  const rl = mesh.r_lines.filter(v => v <= rmax + 1e-6), zl = mesh.z_lines.filter(v => v <= zmax + 1e-6);
  const tops = depthLayout(r).tops;
  let g = "";
  // layer bands
  r.layers.forEach((L, i) => {
    const z0 = tops[i], z1 = (i < r.layers.length - 1) ? tops[i + 1] : zmax;
    if (z0 >= zmax) return;
    g += '<rect x="' + sx(0) + '" y="' + sy(z0).toFixed(1) + '" width="' + (sx(rmax) - sx(0)) + '" height="' + (sy(Math.min(z1, zmax)) - sy(z0)).toFixed(1) + '" fill="' + layerFill(i) + '" opacity="0.45"/>';
  });
  // grid lines
  for (const rv of rl) g += '<line x1="' + sx(rv).toFixed(1) + '" x2="' + sx(rv).toFixed(1) + '" y1="' + sy(0) + '" y2="' + sy(zmax) + '" stroke="#9a988f" stroke-width="0.35"/>';
  for (const zv of zl) g += '<line x1="' + sx(0) + '" x2="' + sx(rmax) + '" y1="' + sy(zv).toFixed(1) + '" y2="' + sy(zv).toFixed(1) + '" stroke="#9a988f" stroke-width="0.35"/>';
  // interfaces bold
  for (const z of mesh.interfaces) if (z <= zmax) g += '<line x1="' + sx(0) + '" x2="' + sx(rmax) + '" y1="' + sy(z) + '" y2="' + sy(z) + '" stroke="#333" stroke-width="1"/>';
  // load patch (0..a) at the surface
  g += '<rect x="' + sx(0) + '" y="' + (sy(0) - 6) + '" width="' + (sx(Math.min(a, rmax)) - sx(0)).toFixed(1) + '" height="6" fill="#b3261e"/>';
  g += '<text x="' + sx(Math.min(a, rmax)) + '" y="' + (sy(0) - 9) + '" font-size="11" fill="#b3261e">load radius a = ' + fmt(a, 2) + " in</text>";
  // axes
  for (const z of mesh.interfaces.concat([0]).filter(z => z <= zmax)){
    g += '<text x="' + (ML2 - 6) + '" y="' + (sy(z) + 4) + '" text-anchor="end" font-size="11" fill="#52514e">' + fmt(z, 1) + "</text>";
  }
  for (const t of niceTicks(0, rmax, 8)) if (t <= rmax) g += '<text x="' + sx(t) + '" y="' + (H - MB + 15) + '" text-anchor="middle" font-size="11" fill="#52514e">' + t + "</text>";
  g += '<text x="' + ((ML2 + W - MR2) / 2) + '" y="' + (H - 2) + '" text-anchor="middle" font-size="11" fill="#85837c">radius r (in) — axisymmetric; depth axis in inches, shown to ' + fmt(zmax, 0) + " in of " + fmt(mesh.depth, 0) + " in total</text>";
  el.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" role="img">' + g + "</svg>";
}
function legend(el, series){
  el.innerHTML = series.map(s => '<span style="color:' + s.color + '"><i class="' + (s.dash ? "dash" : "") + '" style="' +
    (s.dash ? "" : "background:" + s.color) + '"></i><span style="color:var(--ink2)">' + s.name + "</span></span>").join("");
}
function xRange(r, prof){
  let lo = Infinity, hi = -Infinity;
  for (const c of r.circles){ lo = Math.min(lo, c[0] - c[2]); hi = Math.max(hi, c[0] + c[2]); }
  const m = Math.max(2.0 * (hi - lo), 12);
  return [Math.max(prof.x_in[0], lo - m), Math.min(prof.x_in[prof.x_in.length - 1], hi + m)];
}
function niceTicks(lo, hi, n){
  const span = hi - lo || 1, step0 = Math.pow(10, Math.floor(Math.log10(span / n)));
  const step = [1, 2, 2.5, 5, 10].map(m => m * step0).find(s => span / s <= n) || step0 * 10;
  const t = []; for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) t.push(Math.abs(v) < 1e-9 ? 0 : v);
  return t;
}
const W = 860, ML = 62, MR = 16;
function lineChart(el, X, series, xr, circles){
  const H = 250, MT = 10, MB = 34;
  const idx = X.map((x, i) => i).filter(i => X[i] >= xr[0] && X[i] <= xr[1]);
  let lo = 0, hi = 0;
  for (const s of series) for (const i of idx){ lo = Math.min(lo, s.y[i]); hi = Math.max(hi, s.y[i]); }
  const pad = 0.08 * (hi - lo || 1); if (hi > 0) hi += pad; if (lo < 0) lo -= pad;
  const sx = x => ML + (x - xr[0]) / (xr[1] - xr[0]) * (W - ML - MR), sy = y => MT + (hi - y) / (hi - lo) * (H - MT - MB);
  let g = "";
  // tire contact extents (merged along x)
  const ext = contactExtents(circles);
  for (const e of ext) g += '<rect x="' + sx(e[0]) + '" y="' + MT + '" width="' + (sx(e[1]) - sx(e[0])) + '" height="' + (H - MT - MB) + '" fill="#000" opacity=".045"/>';
  for (const t of niceTicks(lo, hi, 6)){
    g += '<line x1="' + ML + '" x2="' + (W - MR) + '" y1="' + sy(t) + '" y2="' + sy(t) + '" stroke="' + (t === 0 ? "#9a988f" : "#ebe9e2") + '" stroke-width="1"/>';
    g += '<text x="' + (ML - 8) + '" y="' + (sy(t) + 4) + '" text-anchor="end" font-size="11.5" fill="#52514e">' + fmt(t, 0) + "</text>";
  }
  for (const t of niceTicks(xr[0], xr[1], 10)) g += '<text x="' + sx(t) + '" y="' + (H - MB + 16) + '" text-anchor="middle" font-size="11.5" fill="#52514e">' + t + "</text>";
  g += '<text x="' + (ML + (W - ML - MR) / 2) + '" y="' + (H - 3) + '" text-anchor="middle" font-size="11.5" fill="#85837c">x, across the lane (in) — shaded: tire contact</text>';
  for (const s of series){
    g += '<path d="' + idx.map((i, k) => (k ? "L" : "M") + sx(X[i]).toFixed(1) + " " + sy(s.y[i]).toFixed(1)).join("") + '" fill="none" stroke="' + s.color + '" stroke-width="2" stroke-linejoin="round"' + (s.dash ? ' stroke-dasharray="6 4"' : "") + "/>";
  }
  g += '<line id="cx" y1="' + MT + '" y2="' + (H - MB) + '" stroke="#85837c" stroke-width="1" visibility="hidden"/>';
  series.forEach((s, k) => g += '<circle class="dot" r="4" fill="' + s.color + '" stroke="#fcfcfb" stroke-width="2" visibility="hidden"/>');
  el.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" role="img">' + g + '<rect x="' + ML + '" y="' + MT + '" width="' + (W - ML - MR) + '" height="' + (H - MT - MB) + '" fill="transparent"/></svg><div class="tip"></div>';
  const svg = el.firstElementChild, tip = el.lastElementChild, cx = svg.querySelector("#cx"), dots = svg.querySelectorAll(".dot");
  svg.onmousemove = ev => {
    const b = svg.getBoundingClientRect(), px = (ev.clientX - b.left) / b.width * W;
    const xv = xr[0] + (px - ML) / (W - ML - MR) * (xr[1] - xr[0]);
    if (xv < xr[0] || xv > xr[1]){ svg.onmouseleave(); return; }
    let best = idx[0]; for (const i of idx) if (Math.abs(X[i] - xv) < Math.abs(X[best] - xv)) best = i;
    cx.setAttribute("x1", sx(X[best])); cx.setAttribute("x2", sx(X[best])); cx.setAttribute("visibility", "visible");
    series.forEach((s, k) => { dots[k].setAttribute("cx", sx(X[best])); dots[k].setAttribute("cy", sy(s.y[best])); dots[k].setAttribute("visibility", "visible"); });
    tip.innerHTML = "x = " + fmt(X[best], 2) + " in<br>" + series.map(s => '<i style="background:' + s.color + '"></i>' + s.name + " " + sgn(s.y[best]) + " με").join("<br>");
    tip.style.display = "block";
    const left = sx(X[best]) / W * b.width;
    tip.style.left = (left > b.width * 0.7 ? left - tip.offsetWidth - 12 : left + 12) + "px"; tip.style.top = "14px";
  };
  svg.onmouseleave = () => { cx.setAttribute("visibility", "hidden"); dots.forEach(d => d.setAttribute("visibility", "hidden")); tip.style.display = "none"; };
}
function contactExtents(circles){
  const iv = circles.map(c => [c[0] - c[2], c[0] + c[2]]).sort((a, b) => a[0] - b[0]); const out = [];
  for (const v of iv){ if (out.length && v[0] <= out[out.length - 1][1] + 1e-6) out[out.length - 1][1] = Math.max(out[out.length - 1][1], v[1]); else out.push(v.slice()); }
  return out;
}
function planView(el, circles, xr){
  let ylo = Infinity, yhi = -Infinity, plo = Infinity, phi = -Infinity;
  for (const c of circles){ ylo = Math.min(ylo, c[1] - c[2]); yhi = Math.max(yhi, c[1] + c[2]); plo = Math.min(plo, c[3]); phi = Math.max(phi, c[3]); }
  const k = (W - ML - MR) / (xr[1] - xr[0]);                         // equal scale in x and y
  const half = Math.max(yhi, -ylo) + 1.0, H = Math.max(90, 2 * half * k + 44), cy = (H - 24) / 2;
  const sx = x => ML + (x - xr[0]) * k, sy = y => cy - y * k;
  const steps = ["#cde2fb", "#9ec5f4", "#6da7ec", "#2a78d6", "#184f95"];
  const col = p => phi - plo < 1e-9 ? steps[3] : steps[Math.min(4, Math.floor((p - plo) / (phi - plo) * 5))];
  let g = '<line x1="' + ML + '" x2="' + (W - MR) + '" y1="' + cy + '" y2="' + cy + '" stroke="#ebe9e2"/>';
  for (const t of niceTicks(xr[0], xr[1], 10)) g += '<text x="' + sx(t) + '" y="' + (H - 6) + '" text-anchor="middle" font-size="11.5" fill="#52514e">' + t + "</text>";
  for (const c of circles) g += '<circle cx="' + sx(c[0]).toFixed(1) + '" cy="' + sy(c[1]).toFixed(1) + '" r="' + (c[2] * k).toFixed(1) + '" fill="' + col(c[3]) + '" stroke="#fcfcfb" stroke-width="1"><title>x ' + c[0].toFixed(2) + ", y " + c[1].toFixed(2) + " in · radius " + c[2].toFixed(3) + " in · " + c[3].toFixed(1) + " psi</title></circle>";
  g += '<text x="' + (ML - 8) + '" y="' + (cy + 4) + '" text-anchor="end" font-size="11.5" fill="#52514e">y = 0</text>';
  const note = phi - plo < 1e-9 ? fmt(plo, 1) + " psi" : "contact pressure " + fmt(plo, 0) + " psi (light) to " + fmt(phi, 0) + " psi (dark)";
  g += '<text x="' + (W - MR) + '" y="14" text-anchor="end" font-size="11.5" fill="#85837c">' + note + " · travel direction is vertical</text>";
  el.innerHTML = '<svg viewBox="0 0 ' + W + " " + H.toFixed(0) + '" role="img">' + g + "</svg>";
}
// ---------------------------------------------------------------- export
const csv = rows => rows.map(r => r.map(x => /[",\n]/.test(String(x)) ? '"' + String(x).replace(/"/g, '""') + '"' : x).join(",")).join("\n") + "\n";
$("csvTable").onclick = () => download("nartfem_batch_results.csv", csv(tableRows()), "text/csv");
$("copyTable").onclick = async () => {
  const text = tableRows().map(r => r.join("\t")).join("\n");
  try { await navigator.clipboard.writeText(text); setMsg("Table copied. Paste it into Excel.", "ok"); }
  catch(e){ download("nartfem_batch_results.tsv", text); }
};
function circlesBlock(){
  const num = v => { const s = (+v).toFixed(4).replace(/\.?0+$/, ""); return s === "-0" ? "0" : s; };
  const lines = RESULT.cases[SEL].circles.map(c =>
    '    {"x_in": ' + num(c[0]) + ', "y_in": ' + num(c[1]) + ', "radius_in": ' + num(c[2]) + ', "pressure_psi": ' + num(c[3]) + "}");
  return '"load": {\n  "type": "circles",\n  "circles": [\n' + lines.join(",\n") + "\n  ]\n}";
}
$("copyCircles").onclick = async () => {
  const text = circlesBlock();
  try {
    await navigator.clipboard.writeText(text);
    setMsg("Copied " + RESULT.cases[SEL].circles.length + ' circles as a "circles" load block. Paste it over the "load" block in the Input, then edit any x_in / y_in.', "ok");
  } catch(e){ download("nartfem_circles_load.json", text + "\n", "application/json"); }
};
$("csvProfile").onclick = () => {
  const r = RESULT.cases[SEL], engs = shownEngines(r), x = r.engines[engs[0]].profile.x_in;
  const head = ["x_in"], cols = [];
  for (const e of engs){
    const p = r.engines[e].profile, lab = engs.length > 1 ? "_" + ENGMETA[e].label : "";
    head.push("eps_xx_AC_bottom" + lab, "eps_yy_AC_bottom" + lab, "eps_zz_subgrade_top" + lab);
    cols.push(p.eps_xx, p.eps_yy, p.eps_zz);
  }
  const rows = [head];
  x.forEach((xv, i) => rows.push([xv].concat(cols.map(c => c[i]))));
  download("strain_profile.csv", csv(rows), "text/csv");
};
</script>
</body>
</html>
"""
