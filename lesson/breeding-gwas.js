"use strict";

const breedingTrait = $("#breeding-trait");
const breedingMarker = $("#breeding-marker");
const breedingModel = $("#breeding-model");
const breedingReveal = $("#breeding-reveal");
const breedingSeed = $("#breeding-seed");
const breedingOffspring = $("#breeding-offspring");
const breedingStructure = $("#breeding-structure");
const breedingFamilies = 48;
let breedingTrial;
let breedingScan;
let breedingPoints = [];

function breedingNormal(random) {
  return Math.sqrt(-2 * Math.log(1 - random())) * Math.cos(2 * Math.PI * random());
}

function makeBreedingTrial(seed, totalOffspring = 576, strongStructure = false) {
  const random = seededRandom(seed);
  const markerCount = 400;
  const tagWindow = 0.5; // Four assayed SNPs flank each simulated QTL.
  const chromosomes = [1, 2, 3].map((chromosome) => {
    const markers = Array.from({ length: markerCount }, (_, i) => ({
      chromosome, position: (i + 0.5) * 100 / markerCount, marker: (chromosome - 1) * markerCount + i
    }));
    const qtls = [17, 47, 77].map((position, i) => ({
      chromosome, position, height: 1.8 * breedingNormal(random),
      resistance: i === 1 && chromosome !== 3 ? (chromosome === 1 ? 15 : -12) : 0
    }));
    for (const marker of markers) {
      marker.tag = qtls.findIndex((qtl) => Math.abs(qtl.position - marker.position) < tagWindow);
    }
    return { markers, qtls, loci: [...markers, ...qtls].sort((a, b) => a.position - b.position) };
  });
  const markers = chromosomes.flatMap((chromosome) => chromosome.markers);
  const qtls = chromosomes.flatMap((chromosome) => chromosome.qtls);
  const trees = [];
  const familiesPerSource = breedingFamilies / 2;
  const minimumPerFamily = Math.floor(totalOffspring / breedingFamilies);
  const extraOffspring = totalOffspring % breedingFamilies;

  for (let family = 0; family < breedingFamilies; family += 1) {
    const source = Math.floor(family / familiesPerSource);
    const allocationOrder = 2 * (family % familiesPerSource) + source;
    const offspringPerFamily = minimumPerFamily + Number(allocationOrder < extraOffspring);
    const familyEffect = breedingNormal(random);
    const parents = chromosomes.map(({ loci, qtls }) => Array.from({ length: 4 }, () => {
      const frequency = source === 0 ? 0.44 : 0.56;
      const causalAlleles = qtls.map(() => Number(random() < frequency));
      return loci.map((locus) => {
        if (locus.marker === undefined) return causalAlleles[qtls.indexOf(locus)];
        if (locus.tag >= 0) {
          const distance = Math.abs(qtls[locus.tag].position - locus.position);
          if (random() < 0.95 - distance * 0.4) return causalAlleles[locus.tag];
        }
        // Ancestry-informative background SNPs carry no direct trait effect.
        const ancestryMarker = strongStructure && locus.tag < 0 && locus.marker % 5 === 0;
        const alternateCommon = (locus.marker / 5) % 2 === source;
        return Number(random() < (ancestryMarker ? (alternateCommon ? 0.8 : 0.2) : frequency));
      });
    }));
    for (let offspring = 0; offspring < offspringPerFamily; offspring += 1) {
      const dosage = new Uint8Array(markers.length);
      let height = 115 + (strongStructure ? 10 : 4) * source + 3 * familyEffect + 4 * breedingNormal(random);
      let resistance = 48 + (strongStructure ? 11 : 5) * source + 4 * familyEffect + 5 * breedingNormal(random);
      chromosomes.forEach(({ loci }, c) => {
        let mother = Number(random() < 0.5), father = 2 + Number(random() < 0.5);
        loci.forEach((locus, i) => {
          if (i > 0) {
            const distance = locus.position - loci[i - 1].position;
            const recombination = (1 - Math.exp(-2 * distance / 100)) / 2;
            if (random() < recombination) mother = 1 - mother;
            if (random() < recombination) father = 5 - father;
          }
          const copies = parents[c][mother][i] + parents[c][father][i];
          if (locus.marker !== undefined) dosage[locus.marker] = copies;
          else {
            height += locus.height * copies;
            resistance += locus.resistance * copies;
          }
        });
      });
      trees.push({ family, source, dosage, height, resistance });
    }
  }
  return { trees, markers, qtls };
}

function hideBreedingScan() {
  breedingScan = null;
  breedingReveal.checked = false;
  breedingReveal.disabled = true;
  $("#breeding-results").hidden = true;
  $("#breeding-scan-status").textContent = "";
}

function generateBreedingTrial() {
  if (!breedingOffspring.reportValidity() || !breedingSeed.reportValidity()) return;
  breedingTrial = makeBreedingTrial(Number(breedingSeed.value), Number(breedingOffspring.value),
    breedingStructure.value === "strong");
  breedingMarker.innerHTML = breedingTrial.markers.map(({ chromosome, position, marker }) =>
    '<option value="' + marker + '">Chr ' + chromosome + ' · ' + position.toFixed(3) + ' cM</option>').join("");
  breedingMarker.value = "15";
  $("#breeding-trial-status").textContent = breedingTrial.trees.length +
    " offspring · " + breedingFamilies + " full-sib families · 2 breeding sources · " + breedingTrial.markers.length + " markers · " +
    breedingStructure.selectedOptions[0].textContent.toLowerCase();
  hideBreedingScan();
  drawBreedingMarker();
}

function breedingUnit() {
  return breedingTrait.value === "height" ? "cm" : "points";
}

function markerQuantile(sorted, fraction) {
  const index = (sorted.length - 1) * fraction;
  const lower = Math.floor(index);
  return sorted[lower] + (index - lower) * (sorted[Math.ceil(index)] - sorted[lower]);
}

function drawBreedingMarker() {
  if ($("#breeding-gwas").hidden || !breedingScan) return;
  const { trees } = breedingTrial;
  const marker = Number(breedingMarker.value);
  const trait = breedingTrait.value;
  const values = trees.map((tree) => tree[trait]);
  const dosage = trees.map((tree) => tree.dosage[marker]);
  const raw = prepareAssociation(values, trees.map(() => 0), 1)(dosage);
  const fit = breedingScan.results.find(({ locus }) => locus === marker);
  const mean = values.reduce((sum, value) => sum + value, 0) / values.length;
  const meanDosage = dosage.reduce((sum, value) => sum + value, 0) / dosage.length;
  const predict = (model, copies) => mean + model.effect * (copies - meanDosage);
  const adjusted = breedingModel.value !== "none";
  const displayedFits = adjusted ? [raw, fit].filter(Boolean) : [fit].filter(Boolean);
  const endpoints = displayedFits.flatMap((model) => [predict(model, 0), predict(model, 2)]);
  const low = Math.floor(Math.min(...values, ...endpoints) / 5) * 5;
  const high = Math.ceil(Math.max(...values, ...endpoints) / 5) * 5;
  const byDosage = [0, 1, 2].map((copies) =>
    values.filter((_, i) => dosage[i] === copies).sort((a, b) => a - b));
  const { context: ctx, width, height } = canvasFrame($("#breeding-marker-plot"));
  const left = 44, right = width - 18, top = 23, bottom = height - 42;
  const x = (copies) => left + (copies + 0.5) * (right - left) / 3;
  const y = (value) => bottom - (value - low) / (high - low || 1) * (bottom - top);
  ctx.fillStyle = "#294740";
  ctx.fillText(trait === "height" ? "Height (cm)" : "Resistance score (higher = more resistant)", left, 14);
  for (let i = 0; i <= 4; i += 1) {
    const value = low + i * (high - low) / 4;
    ctx.fillText(value.toFixed(0), 5, y(value) + 4);
    ctx.strokeStyle = "#dce5dc";
    ctx.beginPath(); ctx.moveTo(left, y(value)); ctx.lineTo(right, y(value)); ctx.stroke();
  }
  trees.forEach(({ source }, i) => {
    ctx.fillStyle = colors[source];
    ctx.globalAlpha = 0.28;
    ctx.beginPath(); ctx.arc(x(dosage[i]) + (i % 17 - 8) * 2.3, y(values[i]), 2.5, 0, Math.PI * 2); ctx.fill();
  });
  ctx.globalAlpha = 1;
  byDosage.forEach((observed, copies) => {
    if (!observed.length) return;
    const [q1, median, q3] = [0.25, 0.5, 0.75].map((q) => markerQuantile(observed, q));
    const spread = q3 - q1;
    const first = observed.find((value) => value >= q1 - 1.5 * spread);
    const last = observed.findLast((value) => value <= q3 + 1.5 * spread);
    const center = x(copies), halfBox = Math.min(20, (right - left) / 18);
    ctx.strokeStyle = "#24483d";
    ctx.lineWidth = 1.4;
    ctx.beginPath();
    ctx.moveTo(center, y(first)); ctx.lineTo(center, y(last));
    for (const limit of [first, last]) {
      ctx.moveTo(center - halfBox / 2, y(limit));
      ctx.lineTo(center + halfBox / 2, y(limit));
    }
    ctx.stroke();
    ctx.fillStyle = "rgba(242, 248, 242, .88)";
    ctx.fillRect(center - halfBox, y(q3), 2 * halfBox, y(q1) - y(q3));
    ctx.strokeRect(center - halfBox, y(q3), 2 * halfBox, y(q1) - y(q3));
    ctx.beginPath(); ctx.moveTo(center - halfBox, y(median)); ctx.lineTo(center + halfBox, y(median)); ctx.stroke();
  });
  function drawFit(model, color, dashed) {
    if (!model) return;
    ctx.strokeStyle = color;
    ctx.lineWidth = 2.6;
    ctx.setLineDash(dashed ? [6, 4] : []);
    ctx.beginPath(); ctx.moveTo(x(0), y(predict(model, 0))); ctx.lineTo(x(2), y(predict(model, 2))); ctx.stroke();
    ctx.setLineDash([]);
  }
  if (adjusted) drawFit(raw, "#5b6578", true);
  drawFit(fit, "#835508", false);

  ctx.fillStyle = "#294740";
  ctx.textAlign = "center";
  byDosage.forEach((observed, copies) => ctx.fillText(copies + " copies · n=" + observed.length, x(copies), bottom + 17));
  ctx.fillText("Alternate allele copies", (left + right) / 2, height - 4);
  drawLineLegend($("#breeding-source-key"), [[0, "Breeding source A"], [1, "Breeding source B"]], false);

  const unit = breedingUnit();
  const locus = breedingTrial.markers[marker];
  const modelText = adjusted && raw ? " The dashed unadjusted line estimates " +
    raw.effect.toFixed(2) + " " + unit + " per copy. The solid line uses the adjusted slope at the average group baseline." : "";
  $("#breeding-marker-model").textContent = fit
    ? "Chr " + locus.chromosome + " · " + locus.position.toFixed(3) + " cM. The solid line predicts " +
      [0, 1, 2].map((copies) => predict(fit, copies).toFixed(1)).join(", ") + " " + unit +
      " for 0, 1 and 2 alternate copies. Each extra copy changes the prediction by " + fit.effect.toFixed(2) +
      " " + unit + " (p = " + fit.p.toExponential(2) + ")." + modelText
    : "This marker has too little genotype variation for the selected model to estimate a slope.";
}

function scanBreedingMarkers(trial, trait, model) {
  const { trees, markers } = trial;
  const groups = trees.map((tree) => model === "family" ? tree.family : model === "source" ? tree.source : 0);
  const groupCount = model === "family" ? breedingFamilies : model === "source" ? 2 : 1;
  const fit = prepareAssociation(trees.map((tree) => tree[trait]), groups, groupCount);
  return markers.flatMap(({ marker, chromosome, position }) => {
    const dosage = trees.map((tree) => tree.dosage[marker]);
    const association = fit(dosage);
    const frequency = dosage.reduce((sum, value) => sum + value, 0) / (2 * trees.length);
    return association ? [{ ...association, locus: marker, chromosome, position, maf: Math.min(frequency, 1 - frequency) }] : [];
  });
}

function scanBreedingTrial() {
  const model = breedingModel.value;
  const trait = breedingTrait.value;
  const results = scanBreedingMarkers(breedingTrial, trait, model);
  const cutoff = 0.05 / Math.max(1, results.length);
  breedingScan = { results, cutoff };
  const comparison = $("#breeding-correction");
  comparison.hidden = model === "none";
  $("#breeding-correction-reading").textContent = "";
  if (model !== "none") {
    const raw = scanBreedingMarkers(breedingTrial, trait, "none");
    const adjustedByLocus = new Map(results.map((marker) => [marker.locus, marker.p]));
    const hits = raw.filter(({ p }) => p < cutoff);
    const planted = breedingTrial.qtls.filter((qtl) => qtl[trait] !== 0);
    const nearbyQtl = (marker) => planted.some((qtl) =>
      qtl.chromosome === marker.chromosome && Math.abs(qtl.position - marker.position) < 10);
    breedingScan.correctionExample = hits.find((marker) =>
      !nearbyQtl(marker) && adjustedByLocus.get(marker.locus) >= cutoff);
    $("#breeding-correction-summary").textContent = "Same trees and significance threshold: " + hits.length +
      " unadjusted hits · " + results.filter(({ p }) => p < cutoff).length + " after correction.";
    $("#breeding-correction-marker").hidden = !breedingScan.correctionExample;
  }
  const top = results.reduce((best, marker) => !best || marker.p < best.p ? marker : best, null);
  if (top) breedingMarker.value = top.locus;
  breedingReveal.disabled = false;
  $("#breeding-results").hidden = false;
  const significant = results.filter(({ p }) => p < cutoff).length;
  $("#breeding-scan-status").textContent = results.length + " markers tested · " + significant +
    " pass the Bonferroni threshold. SNPs near a QTL can tag it. Shared ancestry can also create peaks.";
  drawBreedingScan();
  drawBreedingMarker();
}

function drawBreedingScan() {
  if ($("#breeding-gwas").hidden || !breedingScan) return;
  const { results, cutoff } = breedingScan;
  const reveal = breedingReveal.checked;
  const trait = breedingTrait.value;
  const qtls = breedingTrial.qtls.filter((qtl) => qtl[trait] !== 0);
  const { context: ctx, width, height } = canvasFrame($("#breeding-manhattan"));
  const left = 42, right = width - 18, top = 18, bottom = height - 43;
  const score = (p) => -Math.log10(Math.max(1e-300, p));
  const max = Math.max(4, score(cutoff) + 1, ...results.map(({ p }) => score(p) * 1.08));
  const x = (chromosome, position) => left + ((chromosome - 1) * 100 + position) / 300 * (right - left);
  const y = (value) => bottom - value / max * (bottom - top);
  ctx.fillStyle = "#294740";
  ctx.fillText("−log₁₀(p)", 3, 15);
  for (let chromosome = 1; chromosome <= 3; chromosome += 1) {
    ctx.fillStyle = chromosome % 2 ? "#edf4ef" : "#f7f4eb";
    ctx.fillRect(x(chromosome, 0), top, x(chromosome, 100) - x(chromosome, 0), bottom - top);
    ctx.fillStyle = "#294740";
    ctx.fillText("Chr " + chromosome, x(chromosome, 42), bottom + 20);
  }
  for (const value of [0, max / 2, max]) ctx.fillText(value.toFixed(1), 5, y(value) + 4);
  ctx.strokeStyle = "#a94934";
  ctx.setLineDash([6, 4]);
  ctx.beginPath(); ctx.moveTo(left, y(score(cutoff))); ctx.lineTo(right, y(score(cutoff))); ctx.stroke();
  ctx.setLineDash([]);
  if (reveal) for (const { chromosome, position } of qtls) {
    ctx.strokeStyle = "#af6b24";
    ctx.beginPath(); ctx.moveTo(x(chromosome, position), top); ctx.lineTo(x(chromosome, position), bottom); ctx.stroke();
  }
  breedingPoints = results.map((marker) => ({ marker, x: x(marker.chromosome, marker.position), y: y(score(marker.p)) }));
  ctx.globalAlpha = 0.75;
  for (const { marker: { chromosome, p, locus }, x: px, y: py } of breedingPoints) {
    ctx.fillStyle = colors[(chromosome - 1) * 2];
    ctx.beginPath(); ctx.arc(px, py, p < cutoff ? 4 : 2.4, 0, Math.PI * 2); ctx.fill();
    if (locus === Number(breedingMarker.value)) {
      ctx.strokeStyle = "#182f29";
      ctx.beginPath(); ctx.arc(px, py, 6, 0, Math.PI * 2); ctx.stroke();
    }
  }
  ctx.globalAlpha = 1;
  ctx.fillStyle = "#294740";
  ctx.textAlign = "center";
  ctx.fillText("Simulated genetic position", (left + right) / 2, height - 6);
  $("#breeding-hits").innerHTML = associationCards(results, breedingUnit() + " per allele", new Set(), cutoff);
  const truth = $("#breeding-truth");
  truth.hidden = !reveal;
  truth.textContent = "Vertical orange lines mark the simulated QTL. " +
    qtls.map((qtl) => "Chr " + qtl.chromosome + " at " + qtl.position + " cM (" +
      qtl[trait].toFixed(1) + " " + breedingUnit() + " per allele)").join(" · ") +
    ". The measured SNPs flank these sites.";
}

$("#breeding-generate").addEventListener("click", generateBreedingTrial);
$("#breeding-scan").addEventListener("click", scanBreedingTrial);
function redrawBreedingSelection() {
  drawBreedingMarker();
  drawBreedingScan();
}

$("#breeding-manhattan").addEventListener("click", (event) => {
  const { left, top } = event.currentTarget.getBoundingClientRect();
  const x = event.clientX - left, y = event.clientY - top;
  let nearest, distance = 14;
  for (const point of breedingPoints) {
    const next = Math.hypot(point.x - x, point.y - y);
    if (next < distance) { nearest = point; distance = next; }
  }
  if (!nearest) return;
  breedingMarker.value = nearest.marker.locus;
  redrawBreedingSelection();
});
$("#breeding-correction-marker").addEventListener("click", () => {
  const marker = breedingScan.correctionExample;
  breedingMarker.value = marker.locus;
  redrawBreedingSelection();
  const trait = breedingTrait.value;
  const readings = [0, 1].map((source) => {
    const trees = breedingTrial.trees.filter((tree) => tree.source === source);
    const frequency = trees.reduce((sum, tree) => sum + tree.dosage[marker.locus], 0) / (2 * trees.length);
    const mean = trees.reduce((sum, tree) => sum + tree[trait], 0) / trees.length;
    return "Source " + (source === 0 ? "A" : "B") + ": " + (100 * frequency).toFixed(0) +
      "% alternate allele, mean " + mean.toFixed(1) + " " + breedingUnit();
  });
  const corrected = breedingScan.results.find(({ locus }) => locus === marker.locus);
  $("#breeding-correction-reading").textContent = "SNP " + (marker.locus + 1) + " · " +
    readings.join(" · ") + ". Unadjusted p = " + marker.p.toExponential(2) + ", corrected p = " +
    corrected.p.toExponential(2) + ". The dot colors and fitted lines below show the contrast.";
});
breedingMarker.addEventListener("change", redrawBreedingSelection);
breedingModel.addEventListener("change", hideBreedingScan);
breedingTrait.addEventListener("change", () => { hideBreedingScan(); drawBreedingMarker(); });
breedingReveal.addEventListener("change", drawBreedingScan);
window.addEventListener("hashchange", () => { drawBreedingMarker(); drawBreedingScan(); });
window.addEventListener("resize", () => { drawBreedingMarker(); drawBreedingScan(); });
generateBreedingTrial();
