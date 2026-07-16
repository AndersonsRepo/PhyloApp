// Intron-structure renderer — rebuilt 2026.
// Was: intron markers drawn at raw residue coordinates on a fixed 250px canvas, so any intron
// past residue 250 fell off the canvas (the original "#TODO: Intron issue"), and the backbone ran
// off-canvas too. Now: an SVG lollipop track per ortholog on a SHARED residue scale, so conserved
// intron positions line up vertically across orthologs (the whole point of the comparison). Markers
// are phase-colored (the original Black/Blue/Grey encoding, cleaned), with hover + a phase legend.
// Keeps the Delete function.

var SVGNS = "http://www.w3.org/2000/svg";
var deletedSequences = [];

// original app encodes intron phase by color; map those to clean phase colors + labels.
// (Black/Blue/Grey -> phase 0/1/2 is the standard convention; verify with the original author.)
var PHASE = {
  Black: { color: '#334155', label: 'Phase 0' },
  Blue:  { color: '#0072B2', label: 'Phase 1' },
  Grey:  { color: '#94a3b8', label: 'Phase 2' },
  Gray:  { color: '#94a3b8', label: 'Phase 2' }
};
var FALLBACK = ['#E69F00', '#009E73', '#CC79A7', '#D55E00'];
var phaseSeen = {};   // label -> color, for the legend

function postSequences() { return deletedSequences.join(' '); }

function phaseFor(bg) {
  if (PHASE[bg]) { phaseSeen[PHASE[bg].label] = PHASE[bg].color; return PHASE[bg]; }
  var label = String(bg);
  if (!(label in phaseSeen)) phaseSeen[label] = FALLBACK[Object.keys(phaseSeen).length % FALLBACK.length];
  return { color: phaseSeen[label], label: label };
}
function svgEl(tag, attrs, parent) {
  var e = document.createElementNS(SVGNS, tag);
  for (var k in attrs) e.setAttribute(k, attrs[k]);
  if (parent) parent.appendChild(e);
  return e;
}

function sequenceData(data) {
  var sequences = (data && data.Sequences) || [];
  var table = document.getElementById('sequenceTable');
  if (!table) return;

  // shared residue scale across orthologs so conserved intron positions align
  var maxLen = 1;
  sequences.forEach(function (s) { if (s.len > maxLen) maxLen = s.len; });

  var VW = 780, PAD = 12, headR = 5, stem = 15, topPad = 8;
  var h = topPad + stem + headR * 2 + 16;
  var baseY = topPad + stem + headR;                 // backbone y (heads sit above it)
  function scaleX(pos) { return PAD + (pos / maxLen) * (VW - 2 * PAD); }

  sequences.forEach(function (seq) {
    var introns = (seq.introns || []);
    var len = seq.len || 0;

    var row = table.insertRow();

    var nameCell = row.insertCell();
    nameCell.className = "gc-options";
    var acc = document.createElement('div');
    acc.className = "gc-accession"; acc.textContent = seq.name;
    nameCell.appendChild(acc);
    var meta = document.createElement('div');
    meta.style.cssText = "font-size:.72rem;color:var(--muted);margin:2px 0 8px;";
    meta.textContent = len + " aa · " + introns.length + " introns";
    nameCell.appendChild(meta);
    var del = document.createElement('label');
    del.className = "gc-toggle";
    var di = document.createElement('input'); di.type = "checkbox";
    var dtext = document.createElement('span'); dtext.textContent = "Delete";
    del.appendChild(di); del.appendChild(dtext);
    nameCell.appendChild(del);

    var trackCell = row.insertCell();
    var svg = svgEl('svg', { width: VW, height: h, viewBox: "0 0 " + VW + " " + h, class: 'intron-svg' }, trackCell);
    di.addEventListener('change', function () {
      svg.style.opacity = this.checked ? "0.25" : "1";
      var i = deletedSequences.indexOf(seq.name);
      if (this.checked && i < 0) deletedSequences.push(seq.name);
      else if (!this.checked && i > -1) deletedSequences.splice(i, 1);
    });

    // backbone (protein length on the shared scale)
    svgEl('line', { x1: scaleX(0), y1: baseY, x2: scaleX(len), y2: baseY,
      stroke: '#cfd8e5', 'stroke-width': 3, 'stroke-linecap': 'round' }, svg);

    // intron markers as lollipops (stem + phase-colored head)
    introns.forEach(function (intr) {
      var pos = (intr.realLocation != null) ? intr.realLocation : intr.startLocation;
      var x = scaleX(pos);
      var ph = phaseFor(intr.background);
      var g = svgEl('g', {}, svg);
      svgEl('line', { x1: x, y1: baseY, x2: x, y2: baseY - stem, stroke: ph.color, 'stroke-width': 1.5 }, g);
      svgEl('circle', { cx: x, cy: baseY - stem, r: headR, fill: ph.color, stroke: '#fff', 'stroke-width': 1 }, g);
      svgEl('title', {}, g).textContent = ph.label + " intron @ residue " + pos;
    });
  });

  buildLegend();
}

function buildLegend() {
  var lg = document.getElementById('legend');
  if (!lg) return;
  Object.keys(phaseSeen).sort().forEach(function (label) {
    var row = lg.insertRow();
    var c = row.insertCell();
    var sw = document.createElement('span');
    sw.style.cssText = "display:inline-block;width:14px;height:14px;border-radius:50%;" +
      "border:1px solid var(--border-strong);background:" + phaseSeen[label];
    c.appendChild(sw);
    var n = row.insertCell();
    n.textContent = label;
    n.style.cssText = "padding-left:8px;font-size:.82rem;";
  });
}
