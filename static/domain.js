// Domain architecture renderer — rebuilt 2026.
// Was: every feature drawn as a 12px-tall all-black diamond (filled with `background`='Black',
// ignoring the per-feature colors) → an unreadable overlapping stack.
// Now: an SVG protein track per ortholog — scale-accurate blocks on a backbone, lane-packed so
// overlapping features stay legible, one coherent palette (stable per feature name), per-feature
// hover (<title>) for the long UniProt descriptions, and a chip legend. Keeps the Delete function.

var PALETTE = ['#0072B2', '#E69F00', '#009E73', '#CC79A7', '#56B4E9', '#D55E00', '#8C6BB1', '#117733',
               '#AA4499', '#44AA99', '#DDCC77', '#882255', '#6699CC', '#999933', '#661100', '#EE99AA'];
var SVGNS = "http://www.w3.org/2000/svg";
var domainColors = {};        // shortName -> color, stable across all rows
var deletedSequences = [];

function postSequences() {           // kept for parity with the original export hook
  return deletedSequences.join(' ');
}

function shortName(n) {
  // feature names are often long UniProt descriptions ("Interaction with CCAR2. /evidence=...")
  return String(n).split('.')[0].split('/')[0].trim();
}
function colorFor(name) {
  var key = shortName(name);
  if (!(key in domainColors)) domainColors[key] = PALETTE[Object.keys(domainColors).length % PALETTE.length];
  return domainColors[key];
}
function svgEl(tag, attrs, parent) {
  var e = document.createElementNS(SVGNS, tag);
  for (var k in attrs) e.setAttribute(k, attrs[k]);
  if (parent) parent.appendChild(e);
  return e;
}

// Greedy interval packing: each feature drops into the first lane whose last block ends
// at/before this feature's start; else a new lane. Keeps dense overlapping features legible.
function packLanes(domains) {
  var sorted = domains.slice().sort(function (a, b) {
    return a.startLocation - b.startLocation || b.endLocation - a.endLocation;
  });
  var laneEnds = [];
  sorted.forEach(function (d) {
    for (var i = 0; i < laneEnds.length; i++) {
      if (d.startLocation >= laneEnds[i]) { d._lane = i; laneEnds[i] = d.endLocation; return; }
    }
    d._lane = laneEnds.length; laneEnds.push(d.endLocation);
  });
  return laneEnds.length;
}

function sequenceData(data) {
  var sequences = (data && data.Sequences) || [];
  var table = document.getElementById('sequenceTable');
  if (!table) return;

  // shared residue scale across all proteins so ortholog rows line up for comparison
  var maxLen = 1;
  sequences.forEach(function (s) {
    (s.domains || []).forEach(function (d) { if (d.endLocation > maxLen) maxLen = d.endLocation; });
  });

  var VW = 780, PAD = 10, laneH = 15, laneGap = 4, topPad = 8, botPad = 12;
  function scaleX(pos) { return PAD + (pos / maxLen) * (VW - 2 * PAD); }

  sequences.forEach(function (seq) {
    var doms = (seq.domains || []).filter(function (d) { return d && d.name != null; });
    var lanes = Math.max(1, packLanes(doms));
    var protLen = doms.reduce(function (m, d) { return Math.max(m, d.endLocation); }, 0);
    var h = topPad + lanes * (laneH + laneGap) + botPad;
    var baseY = h - botPad / 2;

    var row = table.insertRow();

    var nameCell = row.insertCell();
    nameCell.className = "gc-options";
    var acc = document.createElement('div');
    acc.className = "gc-accession"; acc.textContent = seq.name;
    nameCell.appendChild(acc);
    var meta = document.createElement('div');
    meta.style.cssText = "font-size:.72rem;color:var(--muted);margin:2px 0 8px;";
    meta.textContent = protLen + " aa · " + doms.length + " features";
    nameCell.appendChild(meta);
    var del = document.createElement('label');
    del.className = "gc-toggle";
    var di = document.createElement('input'); di.type = "checkbox";
    var dtext = document.createElement('span'); dtext.textContent = "Delete";
    del.appendChild(di); del.appendChild(dtext);
    nameCell.appendChild(del);

    var trackCell = row.insertCell();
    var svg = svgEl('svg', { width: VW, height: h, viewBox: "0 0 " + VW + " " + h, class: 'dom-svg' }, trackCell);
    di.addEventListener('change', function () {
      svg.style.opacity = this.checked ? "0.25" : "1";
      var i = deletedSequences.indexOf(seq.name);
      if (this.checked && i < 0) deletedSequences.push(seq.name);
      else if (!this.checked && i > -1) deletedSequences.splice(i, 1);
    });

    // protein backbone (its own length, on the shared scale)
    svgEl('line', { x1: scaleX(0), y1: baseY, x2: scaleX(protLen), y2: baseY,
      stroke: '#cfd8e5', 'stroke-width': 3, 'stroke-linecap': 'round' }, svg);

    doms.forEach(function (d) {
      var y = topPad + d._lane * (laneH + laneGap);
      var xs = scaleX(d.startLocation), w = Math.max(2, scaleX(d.endLocation) - xs);
      var g = svgEl('g', {}, svg);
      svgEl('rect', { x: xs, y: y, width: w, height: laneH, rx: 4,
        fill: colorFor(d.name), stroke: '#334155', 'stroke-width': 0.75, 'fill-opacity': 0.92 }, g);
      svgEl('title', {}, g).textContent =
        shortName(d.name) + "  (" + d.startLocation + "–" + d.endLocation + ")\n" + d.name;
      var label = shortName(d.name);
      if (w > label.length * 6.4) {                     // only label blocks wide enough to fit
        var t = svgEl('text', { x: xs + 5, y: y + laneH - 4, 'font-size': 10,
          'font-family': 'system-ui, sans-serif', fill: '#0f172a' }, svg);
        t.textContent = label;
      }
    });
  });

  buildLegend();
}

function buildLegend() {
  var lg = document.getElementById('legend');
  if (!lg) return;
  Object.keys(domainColors).forEach(function (name) {
    var row = lg.insertRow();
    var c = row.insertCell();
    var sw = document.createElement('span');
    sw.style.cssText = "display:inline-block;width:22px;height:14px;border-radius:4px;" +
      "border:1px solid var(--border-strong);background:" + domainColors[name];
    c.appendChild(sw);
    var n = row.insertCell();
    n.textContent = name;
    n.style.cssText = "padding-left:8px;font-size:.82rem;";
  });
}

// ponytail: runnable check for the only non-trivial logic here (lane packing). Node-only; no-op in browser.
if (typeof module !== 'undefined' && require.main === module) {
  var t = [{ startLocation: 0, endLocation: 10, name: 'a' }, { startLocation: 0, endLocation: 5, name: 'b' },
           { startLocation: 12, endLocation: 20, name: 'c' }, { startLocation: 6, endLocation: 9, name: 'd' }];
  packLanes(t);
  var byLane = {};
  t.forEach(function (d) { (byLane[d._lane] = byLane[d._lane] || []).push(d); });
  var ok = true;
  Object.keys(byLane).forEach(function (k) {
    var list = byLane[k].sort(function (a, b) { return a.startLocation - b.startLocation; });
    for (var i = 1; i < list.length; i++) if (list[i].startLocation < list[i - 1].endLocation) ok = false;
  });
  console.log(ok ? "packLanes OK" : "packLanes OVERLAP BUG", t.map(function (d) { return d._lane; }));
  if (!ok) process.exit(1);
}
