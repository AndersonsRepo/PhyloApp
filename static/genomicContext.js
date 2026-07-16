var deletedSequences = [];
var domainHeight = 48;
var domainTop = 1;
var domainStart = 26;
var domainEnd = 225;
var domainWidth = domainEnd - domainStart;
var motifEnd = 250;
var motifStart = 0;
var motifTop = 0;
var motifBottom = 50;
var motifHeight = 50;
var motifWidth = 250;
var arrowWidth = 25;
var domainCount = 0;
var legend = [];
var geneLegend = [];
var domains = [];
var genes = [];
var allDomains = [];
var allMotifs = [];
var selectedMotifs = [];
var colorStack = ['yellow', 'green'];
var highlightedMotifs = 0;

// ponytail: one designed accessible palette (Okabe-Ito + Paul Tol qualitative) replaces the
// server's per-domain rainbow. Assigned by legend order, stable per domain name. 16 distinct
// hues before it has to cycle — the p53 set alone has 20+ domains, so distinctness matters.
var PALETTE = ['#0072B2', '#E69F00', '#009E73', '#CC79A7', '#56B4E9', '#D55E00', '#8C6BB1', '#117733',
               '#AA4499', '#44AA99', '#DDCC77', '#882255', '#6699CC', '#999933', '#661100', '#EE99AA'];
var GENE_TOP = 7, GENE_H = 36, GENE_PAD = 3, GENE_ARROW = 15;

var newData;

function postSequences() {
    let postData = '';
    for(let sequence of deletedSequences){
        postData += sequence + ' ';
    }
    alert(deletedSequences);
    $.post("http://localhost:8080/genomicContext", {'deleted_sequences':postData});
}

function download(filename, text) {
  var element = document.createElement('a');
  element.setAttribute('href', 'data:text/plain;charset=utf-8,' + encodeURIComponent(text));
  element.setAttribute('download', filename);

  element.style.display = 'none';
  document.body.appendChild(element);

  element.click();

  document.body.removeChild(element);
}

function postGCAlignment(postData) {
  $.ajax({
    type: "POST",
    url: "http://localhost:8080/",
      data:{'compared_motifs':postData},
    success: function(response){
      alert(response);
      download("gc_strand.txt", response);
    }
  });
}

function compareMotifs() {
  const myPromise = new Promise(() => {
    setTimeout(() => {
      let postData = [];
      if(selectedMotifs.length == 2){
        for(let motif of selectedMotifs){
          postData.push(motif);
        }
        postData = JSON.stringify(postData);
      }else{
        alert("Please highlight two motifs");
      }
      postGCAlignment(postData)
    }, 0);
  });

}

function sequenceData(data) {
	let sequences = data.Sequences;
	var sequenceId = 0;
  newData = data
	for(let sequence of sequences) {
    var newSequence = new Sequence(sequence, sequenceId);
		sequenceId += 1;
	}
	displayLegend();
}

class DomainColor {
	constructor(domainName, domainColor, motifId) {
		this.name = domainName;
		this.color = domainColor;
		this.motifIds = [motifId];
	}

	addToLegend() {
		domains.push(this.name);
		legend.push(this);
	}

	addMotifId(motifId) {
		this.motifIds.push(motifId);
	}
}

class Domain {
	constructor(data, sequenceId, motifId, domainId) {
    this.parseIndex = data.name.indexOf('.');
    if (this.parseIndex != -1) {
		  this.name = data.name.substring(0, this.parseIndex);
    } else {
		  this.name = data.name;
    }
		this.sequenceId = sequenceId;
		this.motifId = motifId;
		this.domainId = domainId;
    this.color = data.color;
	}

	addColor(){
		let fullId = [this.sequenceId, this.motifId, this.domainId];
		var resolved;
		if(domains.includes(this.name, 0)) {
			var thing = legend.find( ({name}) => name === this.name);
			thing.addMotifId(fullId);
			resolved = thing.color;
		} else {
			resolved = PALETTE[legend.length % PALETTE.length];
			let newDomain = new DomainColor(this.name, resolved, fullId);
			newDomain.addToLegend();
		}
		this.color = resolved;
		newData.Sequences[this.sequenceId].motifs[this.motifId].domains[this.domainId].color = resolved;
	}
}

class Sequence {
	constructor(data, id) {
    this.id = id;
		this.sequenceName = data.name;
		this.motifs = data.motifs;

    var genomicContextTable = document.getElementById('sequenceTable');

    this.sequenceRow = genomicContextTable.insertRow();
    
    this.sequenceDiv = document.createElement("div");
    this.sequenceDiv.id = this.sequenceName + "div";
    this.sequenceDiv.className = "sequence";

    this.addOptions();
    this.addSequence(); 
	  this.sequenceCell.appendChild(this.sequenceDiv);	
	}

  addOptions(){
    this.optionsCell = this.sequenceRow.insertCell();
    this.optionsCell.className = "gc-options";

    let sequenceNameDiv = document.createElement("div");
    let sequenceNameText = document.createElement("h3");
    sequenceNameText.className = "gc-accession";
    sequenceNameText.innerHTML += this.sequenceName;
    sequenceNameDiv.appendChild(sequenceNameText);

    let optionsDiv = document.createElement("div");
    optionsDiv.className = "gc-toggles";
    let uid = this.sequenceName.replace(/[^A-Za-z0-9_]/g, "_");

    let reverseDiv = document.createElement("label");
    reverseDiv.className = "gc-toggle";
    let reverseInput = document.createElement("input");
    reverseInput.type = "checkbox";
    reverseInput.addEventListener('change', onClickReverse);
    reverseInput.name = this.sequenceName;
    let reverseText = document.createElement("span");
    reverseText.textContent = "Reverse";
    reverseDiv.appendChild(reverseInput);
    reverseDiv.appendChild(reverseText);

    let deleteDiv = document.createElement("label");
    deleteDiv.className = "gc-toggle";
    let deleteInput = document.createElement("input");
    deleteInput.type = "checkbox";
    deleteInput.name = this.sequenceName;
    deleteInput.addEventListener('change', onClickDelete);
    let deleteText = document.createElement("span");
    deleteText.textContent = "Delete";
    deleteDiv.appendChild(deleteInput);
    deleteDiv.appendChild(deleteText);

    optionsDiv.appendChild(reverseDiv);
    optionsDiv.appendChild(deleteDiv);

    this.optionsCell.appendChild(sequenceNameDiv);
    this.optionsCell.appendChild(optionsDiv);
  }

  addSequence(){
    this.sequenceCell = this.sequenceRow.insertCell(); 
	  var motifId = 0;
	  for(let motif of this.motifs) {
      let newMotif = new MotifDivNode(this.sequenceDiv, motifId, motif, this.id, this.sequenceName);
      allMotifs.push(newMotif);
		  motifId += 1;
	  }

    let maxOrder = motifId*2;
    let startDiv = new EmptyDivNode(this.sequenceDiv, 0, maxOrder);
    let endDiv = new EmptyDivNode(this.sequenceDiv, maxOrder, maxOrder);
  }
}

function registerDomain(domain, sequenceId, motifId, domainId) {
	var newDomain = new Domain(domain, sequenceId, motifId, domainId);
	newDomain.addColor();
	domain.color = newDomain.color;   // reflect resolved palette color onto the source object drawGene reads
	allDomains.push(newDomain);
	domainCount += 1;
	return newDomain;
}

// Single directional gene arrow (chevron). Domain bands are clipped to the arrow shape,
// then a dark outline + a legible outlined label on top. Replaces the old stroked box
// with a bolted-on solid-black triangle.
function genePath(ctx, w, dir) {
  var left = GENE_PAD, right = w - GENE_PAD, top = GENE_TOP, bot = GENE_TOP + GENE_H, mid = GENE_TOP + GENE_H / 2;
  ctx.beginPath();
  if (dir == "<") {
    ctx.moveTo(left + GENE_ARROW, top);
    ctx.lineTo(right, top);
    ctx.lineTo(right, bot);
    ctx.lineTo(left + GENE_ARROW, bot);
    ctx.lineTo(left, mid);
  } else {
    ctx.moveTo(left, top);
    ctx.lineTo(right - GENE_ARROW, top);
    ctx.lineTo(right, mid);
    ctx.lineTo(right - GENE_ARROW, bot);
    ctx.lineTo(left, bot);
  }
  ctx.closePath();
}

function drawGene(canvas, motif, singleColor) {
  var ctx = canvas.getContext('2d');
  var w = canvas.width;
  ctx.clearRect(0, 0, w, canvas.height);
  var dir = motif.direction;

  ctx.save();
  genePath(ctx, w, dir);
  ctx.clip();
  var doms = (motif.domains || []).filter(function (d) { return d.name != null; });
  if (singleColor || doms.length == 0) {
    ctx.fillStyle = singleColor || "#e9edf2";
    ctx.fillRect(0, 0, w, canvas.height);
  } else {
    var bodyL = GENE_PAD, bodyW = (w - GENE_PAD) - GENE_PAD;
    var seg = bodyW / doms.length;
    for (var i = 0; i < doms.length; i++) {
      ctx.fillStyle = doms[i].color;
      ctx.fillRect(bodyL + i * seg, GENE_TOP, seg + 1, GENE_H);
    }
  }
  ctx.restore();

  genePath(ctx, w, dir);
  ctx.lineWidth = 1.5;
  ctx.strokeStyle = "#334155";
  ctx.stroke();

  var tx = (dir == "<") ? GENE_PAD + GENE_ARROW + 6 : GENE_PAD + 8;
  ctx.font = "600 15px system-ui, -apple-system, Helvetica, Arial, sans-serif";
  ctx.textBaseline = "middle";
  ctx.lineJoin = "round";
  ctx.lineWidth = 3;
  ctx.strokeStyle = "rgba(255,255,255,0.9)";
  ctx.strokeText(motif.geneName, tx, GENE_TOP + GENE_H / 2 + 1);
  ctx.fillStyle = "#0f172a";
  ctx.fillText(motif.geneName, tx, GENE_TOP + GENE_H / 2 + 1);
}

function editGene(motifId, motif, chosenColor) {
  drawGene(document.getElementById(motifId), motif, chosenColor);
}

function editMotif(motifId, motif) {
  drawGene(document.getElementById(motifId), motif);
}

function onClickReverse() {
	let sequenceId = this.name + "div"
	let sequenceDiv = document.getElementById(sequenceId);

	if (this.checked) {
		sequenceDiv.className = "reverseSequence";
	} else {
		sequenceDiv.className = "sequence";
	}
}

function onClickDelete() {
	let sequenceId = this.name + "div"
	let sequenceDiv = document.getElementById(sequenceId);

	if (this.checked) {
		sequenceDiv.style.opacity = "0.25";
		deletedSequences.push(this.name);
	} else {
		sequenceDiv.style.opacity = "1";
		let deletedLocation = deletedSequences.indexOf(this.name);
		if (deletedLocation > -1) {
			deletedSequences.splice(deletedLocation, 1);
		}
	}
}

class DivNode {
	constructor(order, sequence) {
    this.div = document.createElement("div");
    this.div.style.width = "250";
    this.order = parseInt(order);
		this.div.style.order = parseInt(order);
		this.sequence = sequence;
	}

	getOrder() {
		return parseInt(this.div.style.order);
	}

	incrementOrder() {
		this.div.style.order = this.getOrder() + 2;
	}

	decrementOrder() {
		this.div.style.order = this.getOrder() - 2;
	}
}
class MotifColor {
	constructor(geneName, geneColor, motifId) {
		this.name = geneName;
		this.color = geneColor;
		this.motifIds = [motifId];
	}

	addToGeneLegend() {
		genes.push(this.name);
		geneLegend.push(this);
	}

	addMotifId(motifId) {
		this.motifIds.push(motifId);
	}
}

class MotifDivNode extends DivNode {
	constructor(sequence, order, motif, sequenceId, sequenceName) {
		super(sequence, order);
	
    this.motifId = order;
    this.order = 1+(2*order);
		this.motif = motif;
		this.canvas = document.createElement('canvas');
		this.context = this.canvas.getContext("2d");
    this.sequenceName = sequenceName;
    this.geneName = this.motif.geneName;
    this.sequence = this.motif.seq

    this.motifName = this.sequenceName + this.geneName;
    const motifName = [this.sequenceName,this.geneName];

    this.canvas.height = motifHeight;
    this.canvas.width = motifWidth;
    this.canvas.id = this.motifName;
    this.canvas.className = "gc-gene";

  
    this.fullId = [sequenceId, this.motifId];
    if(genes.includes(this.geneName, 0)) {
      var thing = geneLegend.find( ({name}) => name === this.geneName.toUpperCase());
      thing.addMotifId(this.fullId);
    } else {
      let newMotif = new MotifColor(this.geneName.toUpperCase(), this.color, this.fullId);
      newMotif.addToGeneLegend();
    }

    var _this = this;

    this.div.addEventListener('click', function (event) {
      if(this.style.backgroundColor != 'yellow' && this.style.backgroundColor != 'green' && highlightedMotifs < 2) {
        var newColor = colorStack.pop();
        for(let motif of allMotifs) {
          if(motif.geneName.toUpperCase() == _this.geneName.toUpperCase()) {
              motif.div.style.backgroundColor = newColor;
            
          }
        }
        highlightedMotifs += 1;
        selectedMotifs.push(_this.sequence.toUpperCase());
      } else if(this.style.backgroundColor == 'yellow' || this.style.backgroundColor == 'green') {
        const removedMotifName = selectedMotifs.indexOf(_this.sequence.toUpperCase());
        colorStack.push(this.style.backgroundColor);
        if(removedMotifName > -1) {
          selectedMotifs.splice(removedMotifName,1);
        }
        for(let motif of allMotifs) {
          if(motif.geneName.toUpperCase() == _this.geneName.toUpperCase()) {
            motif.div.style.backgroundColor = 'transparent';
          }
        }
        highlightedMotifs -= 1;
      }
      
    });

    this.div.id = this.motifName + 'div';
    this.div.className = "gc-motif";
    this.div.style.order = this.order;
    this.div.appendChild(this.canvas);

    var domainId = 0;
    var domainList = this.motif.geneName + " domains:\n";
    for (let domain of this.motif.domains) {
      if (domain.name != null) {
        let newDomain = registerDomain(domain, sequenceId, this.motifId, domainId);
        domainId += 1;
        domainList += '\t' + newDomain.name + '\n';
      }
    }

    if (domainId == 0) {
      domainList += '\tnone';
    }

    this.div.title = domainList;
    drawGene(this.canvas, this.motif);
    this.div.style.width="500";
    sequence.appendChild(this.div);
	}
}

class EmptyDivNode extends DivNode {
	constructor(sequence, order, maxOrder) {
		super(sequence, order);   
    this.sequence = sequence;
    this.order = order;
    this.maxOrder = maxOrder;
    this.div.style.order=order;
    this.div.className = "gc-navgroup";
    var motifDivs = sequence.childNodes;

    this.leftButton = document.createElement("input");
    this.leftButton.type = "button";
    this.leftButton.className = "gc-navbtn";
    this.leftButton.value = "←";
    this.leftButton.title = "Move spacer left";
    this.leftButton.addEventListener('click', ()=>{
      this.moveLeft();
    });
    this.div.appendChild(this.leftButton);

    this.delDivButton = document.createElement("input");
    this.delDivButton.type = "button";
    this.delDivButton.className = "gc-navbtn";
    this.delDivButton.value = "−";
    this.delDivButton.title = "Remove spacer";
    this.delDivButton.addEventListener('click', ()=>{
      this.div.remove();
    });
    this.div.appendChild(this.delDivButton);

    this.addDivButton = document.createElement("input");
    this.addDivButton.type = "button";
    this.addDivButton.className = "gc-navbtn";
    this.addDivButton.value = "+";
    this.addDivButton.title = "Add spacer";
    this.addDivButton.addEventListener('click', ()=>{
      let newNode = new EmptyDivNode(sequence, parseInt(this.div.style.order), this.maxOrder)
    });
    this.div.appendChild(this.addDivButton);

    this.rightButton = document.createElement("input");
    this.rightButton.type = "button";
    this.rightButton.className = "gc-navbtn";
    this.rightButton.value = "→";
    this.rightButton.title = "Move spacer right";
    this.rightButton.addEventListener('click', ()=>{
      this.moveRight();
    });
    this.div.appendChild(this.rightButton);

    sequence.appendChild(this.div);
	}

	moveLeft(){
    let otherNode = this.sequence.childNodes[this.order];
    
    if(this.sequence.className == "sequence" && this.div.style.order > 0){
		  this.decrementOrder();
    } else if (this.sequence.className == "reverseSequence" && this.div.style.order < this.maxOrder){
      this.incrementOrder();
    }
	}	
	
	moveRight() {	
    let otherNode = this.sequence.childNodes[this.order];
    if(this.sequence.className == "sequence" && this.div.style.order < this.maxOrder) {
		  this.incrementOrder();
    } else if (this.sequence.className == "reverseSequence" && this.div.style.order > 0) {
      this.decrementOrder();
    }
	}
}

function displayLegend() {
  var legendTable = document.getElementById('geneLegend');
  for(let item of geneLegend) {
		let legendRow = legendTable.insertRow();

		let legendNameCell = legendRow.insertCell();
		let legendNameDiv = document.createElement("div");
		legendNameDiv.style.textAlign="right";
		legendNameDiv.innerHTML += item.name;	
		legendNameCell.appendChild(legendNameDiv);
    
		let legendColorCell = legendRow.insertCell();
		let changeColorDiv = document.createElement("input");
		changeColorDiv.type = "color";
    changeColorDiv.value = "#FFFFFF";
		changeColorDiv.name = item.name;
		changeColorDiv.addEventListener('change', function() {
      changeGeneColor(changeColorDiv.value, item.motifIds)
    });
		legendColorCell.appendChild(changeColorDiv);
  }

  var legendTable = document.getElementById('legend');
	for(let item of legend) {
		let legendRow = legendTable.insertRow();

		let legendColorCell = legendRow.insertCell();
		let changeColorDiv = document.createElement("input");
		changeColorDiv.type = "color";
    changeColorDiv.value = item.color;
		changeColorDiv.name = item.name;
		changeColorDiv.addEventListener('change', function() {
      changeColor(changeColorDiv.value, item.motifIds)
    });
		legendColorCell.appendChild(changeColorDiv);

		let legendNameCell = legendRow.insertCell();
		let legendNameDiv = document.createElement("div");
		legendNameDiv.style.textAlign="left";
		legendNameDiv.innerHTML += item.name;	
		legendNameCell.appendChild(legendNameDiv);

	}
}

function changeGeneColor(newColor, domains) {

	for(let domain of domains) {
		let motif = newData.Sequences[domain[0]].motifs[domain[1]];
		let motifId = newData.Sequences[domain[0]].name + newData.Sequences[domain[0]].motifs[domain[1]].geneName;
		newData.Sequences[domain[0]].motifs[domain[1]].color = newColor;
		editGene(motifId, motif, newColor);
  }
}
  

function changeColor(newColor, domains) {
	for(let domain of domains) {
		let motif = newData.Sequences[domain[0]].motifs[domain[1]];
		let motifId = newData.Sequences[domain[0]].name + newData.Sequences[domain[0]].motifs[domain[1]].geneName;
		newData.Sequences[domain[0]].motifs[domain[1]].domains[domain[2]].color = newColor;
		editMotif(motifId, motif);
  }
}