"use strict";

const mapCanvas = $("#landscape-map");
const destinationSelect = $("#landscape-destination");
const landscapeWidth = 20;
const landscapeHeight = 14;
const landscapeKmPerUnit = 4;
let standPositions = [];
let dragged = null;

function teachingQtl(loci) {
  const effects = [
    { optimum: 9, days: -6 }, { optimum: 17, days: 7 }, { optimum: 13, days: -4 },
    { optimum: 9, days: -5 }, { optimum: 17, days: 6 }, { optimum: 13, days: 4 }
  ];
  const count = Math.min(effects.length, loci);
  return effects.slice(0, count).map((effect, i) => ({
    ...effect, locus: Math.floor((i + 1) * loci / (count + 1))
  }));
}

function splitClimateQtl(loci) {
  const effects = [
    [8, -6], [9, -5], [10, -4], [11, -3], [12, -2],
    [13, 2], [14, 3], [15, 4], [16, 5], [17, 6]
  ];
  const count = Math.min(effects.length, loci);
  return Array.from({ length: count }, (_, i) => {
    const fraction = (i + 1) / (count + 1);
    const [optimum, days] = effects[Math.floor(fraction * effects.length)];
    return { optimum, days, locus: Math.floor(fraction * loci) };
  });
}

function qtlSurvival(dosage, effect) {
  return (1 + dosage * effect / 2) / Math.max(1, 1 + effect);
}

function qtlEffect(qtl, temperature, strength) {
  return strength * Math.max(-1, 1 - Math.abs(temperature - qtl.optimum) / 3);
}

function standQtlEffect(qtl, stand, landscape) {
  const sum = stand.trees.reduce((total, tree) =>
    total + qtlEffect(qtl, tree === stand || landscape.north === undefined ? stand.temperature :
      temperatureAt(tree.y, landscape.north, landscape.south), landscape.selection), 0);
  return sum / stand.trees.length;
}

function viabilityFrequency(p, s) {
  // Diploid fitnesses for 0, 1, and 2 alternate copies are 1, 1+s/2, and 1+s.
  return Math.max(0, Math.min(1, p * (1 + s * (1 + p) / 2) / (1 + s * p)));
}

function temperatureAt(northing, north, south) {
  return south + (north - south) * (northing / landscapeHeight);
}

function readLandscape(size) {
  const north = Number(form.elements.northTemp.value);
  const south = Number(form.elements.southTemp.value);
  const climate = $("#simple-climate").checked;
  return {
    qtls: climate ? splitClimateQtl(Number(form.elements.loci.value)) : [],
    north: climate ? north : 13, south: climate ? south : 13, mode: modeInput.value,
    peak: Number(form.elements.spatialPeak.value) / 100,
    scale: Number(form.elements.distanceScale.value),
    selection: climate ? Number(form.elements.selection.value) / 100 : 0,
    stands: standPositions.slice(0, size).map((stand) => ({
      ...stand, temperature: climate ? temperatureAt(stand.y, north, south) : 13,
      trees: [stand]
    }))
  };
}

function distanceBetween(a, b, kmPerUnit = landscapeKmPerUnit) {
  return Math.hypot(a.x - b.x, a.y - b.y) * kmPerUnit;
}

function distanceMigration(stands, peak, scale, kmPerUnit = landscapeKmPerUnit) {
  const matrix = stands.map(() => Array(stands.length).fill(0));
  for (let i = 0; i < stands.length; i += 1) {
    for (let j = i + 1; j < stands.length; j += 1) {
      const destinations = stands[i].trees ?? [stands[i]];
      const sources = stands[j].trees ?? [stands[j]];
      let weights = 0;
      for (const a of destinations) {
        for (const b of sources) weights += Math.exp(-distanceBetween(a, b, kmPerUnit) / scale);
      }
      const rate = peak * (weights / (destinations.length * sources.length)) / (stands.length - 1);
      matrix[i][j] = matrix[j][i] = rate;
    }
  }
  return matrix;
}

function ensureStands(size) {
  if (standPositions.length === 0) {
    standPositions = Array.from({ length: size }, (_, i) => ({
      x: Number((2 + 16 * i / (size - 1)).toFixed(2)),
      y: Number((12.6 - 11.2 * i / (size - 1)).toFixed(2))
    }));
  }
  while (standPositions.length < size) {
    const i = standPositions.length;
    const east = [2, 18, 10, 6, 14, 4, 16, 8, 12, 1, 19, 11][i];
    const north = [12.6, 1.4, 7, 10.5, 3.5, 8.5, 5.5, 11.5, 2.5, 6, 8, 4.5][i];
    standPositions.push({ x: east, y: north });
  }
  if (destinationSelect.options.length === size) return;
  const selected = Math.min(Number(destinationSelect.value) || 0, size - 1);
  destinationSelect.innerHTML = standPositions.slice(0, size).map((_, i) =>
    '<option value="' + i + '">Stand ' + populationName(i) + '</option>').join("");
  destinationSelect.value = selected;

}

function syncLandscapeMode() {
  const spatial = modeInput.value === "spatial";
  $("#distance-help").textContent = spatial
    ? "The simulation uses the distance-based rates shown on this map."
    : "Distance-based preview. Use the map rates to apply them in the simulation.";
  $("#use-map-rates").hidden = spatial;
  form.elements.spatialPeak.disabled = Boolean(activeRun);
  form.elements.distanceScale.disabled = Boolean(activeRun);
}

function mapGeometry(width, height) {
  const unit = Math.min((width - 63) / landscapeWidth, (height - 63) / landscapeHeight);
  const left = (width - landscapeWidth * unit) / 2 + 5;
  const bottom = (height + landscapeHeight * unit) / 2;
  return { unit, left, bottom, x: (east) => left + east * unit, y: (north) => bottom - north * unit };
}

function drawLandscape(landscape, routes) {
  if ($("#simulate").hidden) return;
  const { context: ctx, width, height } = canvasFrame(mapCanvas);
  const { x, y } = mapGeometry(width, height);
  const destination = Number(destinationSelect.value);
  const background = ctx.createLinearGradient(0, y(14), 0, y(0));
  const paleBlue = "#d2e7ed", paleHeat = "#f4d0a6";
  background.addColorStop(0, landscape.north <= landscape.south ? paleBlue : paleHeat);
  background.addColorStop(1, landscape.north <= landscape.south ? paleHeat : paleBlue);
  ctx.fillStyle = landscape.north === landscape.south ? "#e5ebe3" : background;
  ctx.fillRect(x(0), y(14), x(20) - x(0), y(0) - y(14));
  ctx.font = "12px system-ui";
  ctx.strokeStyle = "#5e7d7355";
  ctx.setLineDash([3, 5]);
  for (const km of [3.5, 7, 10.5]) {
    ctx.beginPath();
    ctx.moveTo(x(0), y(km));
    ctx.lineTo(x(20), y(km));
    ctx.stroke();
  }
  ctx.setLineDash([]);
  ctx.fillStyle = "#294740";
  ctx.fillText(landscape.north === landscape.south ? "North" : "North · " + landscape.north + " °C", x(0), y(14) - 9);
  ctx.textAlign = "right";
  ctx.fillText(landscape.north === landscape.south ? "South" : "South · " + landscape.south + " °C", x(20), y(0) + 28);
  ctx.textAlign = "center";
  ctx.fillText("East (km)", (x(0) + x(20)) / 2, y(0) + 28);
  for (const km of [0, 5, 10, 15, 20]) ctx.fillText(km * landscapeKmPerUnit, x(km), y(0) + 13);
  for (const km of [0, 7, 14]) ctx.fillText(km * landscapeKmPerUnit, x(0) - 12, y(km) + 4);
  ctx.save();
  ctx.translate(x(0) - 27, (y(0) + y(14)) / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText("North (km)", 0, 0);
  ctx.restore();

  const spots = landscape.stands;
  const incoming = routes[destination];
  const strongest = Math.max(...incoming);
  for (let source = 0; source < spots.length; source += 1) {
    const rate = incoming[source];
    if (rate === 0) continue;
    const relative = rate / strongest;
    ctx.strokeStyle = "rgba(35, 83, 75, " + (0.18 + 0.52 * relative) + ")";
    ctx.lineWidth = 0.75 + 3.5 * relative;
    ctx.beginPath();
    ctx.moveTo(x(spots[source].x), y(spots[source].y));
    ctx.lineTo(x(spots[destination].x), y(spots[destination].y));
    ctx.stroke();
  }

  spots.forEach((stand, index) => {
    const centerX = x(stand.x), centerY = y(stand.y);
    ctx.fillStyle = colors[index];
    if (index === destination) {
      ctx.strokeStyle = colors[index];
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.arc(centerX, centerY, 12, 0, 2 * Math.PI);
      ctx.stroke();
    }
    ctx.beginPath();
    ctx.arc(centerX, centerY, 8, 0, 2 * Math.PI);
    ctx.fill();
    ctx.fillStyle = "#fff";
    ctx.fillText(populationName(index), centerX, centerY + 4);
  });
}

function formatRate(rate) {
  const percent = rate * 100;
  return percent === 0 ? "0%" : Number(percent.toPrecision(3)).toString() + "%";
}

function showPairRates(landscape, routes, destination) {
  const target = landscape.stands[destination];
  const bySource = routes[destination].map((rate, source) => ({ rate, source }))
    .filter(({ source }) => source !== destination).sort((a, b) => b.rate - a.rate);
  const rows = bySource.map(({ rate, source }) => {
    const origin = landscape.stands[source];
    const separation = distanceBetween(origin, target);
    const first = populationName(Math.min(source, destination));
    const second = populationName(Math.max(source, destination));
    return "<li><strong>Stand " + first + " ↔ " + second + "</strong><span>" +
      separation.toFixed(2) + " km between centers · " + formatRate(rate) + " per generation</span></li>";
  }).join("");
  $("#landscape-routes").innerHTML = "<h4>Migration pairs for Stand " + populationName(destination) +
    "</h4><p>Each rate applies in both directions.</p><ul>" + rows + "</ul>";
}

function renderSplitQtlEffects(landscape, destination) {
  const panel = $("#split-qtl-preview");
  panel.hidden = !$("#simple-climate").checked;
  if (panel.hidden) return;
  const stand = landscape.stands[destination];
  $("#split-qtl-effects").innerHTML =
    '<p class="note">Stand ' + populationName(destination) + ' · ' + stand.temperature.toFixed(1) +
    ' °C. Bars show survival with zero, one and two alternate alleles.</p><div class="qtl-cards">' +
    landscape.qtls.map((qtl) => {
      const effect = standQtlEffect(qtl, stand, landscape);
      return '<div class="qtl-card"><strong>SNP ' + (qtl.locus + 1) + '</strong> <small>Optimum ' + qtl.optimum +
        ' °C</small>' + [0, 1, 2].map((dosage) => {
          const percent = (100 * qtlSurvival(dosage, effect)).toFixed(1);
          return '<label class="qtl-bar">' + dosage + '<meter min="0" max="100" value="' + percent +
            '" aria-label="Survival with ' + dosage + ' alternate copies"></meter><span>' + percent + '%</span></label>';
        }).join("") + '</div>';
    }).join("") + '</div>';

}

function updateLandscape() {
  const size = Number(populationInput.value);
  if (!populationInput.validity.valid) return;
  ensureStands(size);
  const landscape = readLandscape(size);
  const routes = distanceMigration(landscape.stands, landscape.peak, Math.max(0.01, landscape.scale));
  const destination = Number(destinationSelect.value);
  showPairRates(landscape, routes, destination);
  renderSplitQtlEffects(landscape, destination);
  drawLandscape(landscape, routes);
}

function mapLocation(event) {
  const rect = mapCanvas.getBoundingClientRect();
  const { unit, left, bottom } = mapGeometry(rect.width, rect.height);
  return { x: (event.clientX - rect.left - left) / unit,
    y: (rect.top + bottom - event.clientY) / unit, unit };
}

mapCanvas.addEventListener("pointerdown", (event) => {
  if (activeRun) return;
  const { x, y, unit } = mapLocation(event);
  const size = Number(populationInput.value);
  if (!populationInput.validity.valid) return;
  const targets = standPositions.slice(0, size).map((stand, i) => ({ ...stand, stand: i }));
  const distances = targets.map((target) => Math.hypot(x - target.x, y - target.y) * unit);
  const nearest = Math.min(...distances);
  if (nearest > 14) {
    if (x >= 0 && x <= landscapeWidth && y >= 0 && y <= landscapeHeight) {
      placeMapTarget({ stand: Number(destinationSelect.value), index: null }, x, y);
    }
    return;
  }
  dragged = targets[distances.indexOf(nearest)];
  destinationSelect.value = dragged.stand;
  updateLandscape();
  mapCanvas.setPointerCapture(event.pointerId);
});

function placeMapTarget(target, x, y) {
  const point = {
    x: Number(Math.max(0, Math.min(landscapeWidth, x)).toFixed(2)),
    y: Number(Math.max(0, Math.min(landscapeHeight, y)).toFixed(2))
  };
  standPositions[target.stand] = point;
  runStatus.textContent = "Locations changed. Run again to update the simulation.";
  updateLandscape();
}

mapCanvas.addEventListener("pointermove", (event) => {
  if (!dragged || activeRun) return;
  const { x, y } = mapLocation(event);
  placeMapTarget(dragged, x, y);
});
mapCanvas.addEventListener("lostpointercapture", () => { dragged = null; });

form.addEventListener("input", updateLandscape);
$("#simple-climate").addEventListener("change", () => {
  $("#simple-climate-controls").hidden = !$("#simple-climate").checked;
  updateLandscape();
});
modeInput.addEventListener("change", () => {
  syncLandscapeMode();
  updateLandscape();
});
destinationSelect.addEventListener("change", updateLandscape);
$("#use-map-rates").addEventListener("click", () => {
  modeInput.value = "spatial";
  modeInput.dispatchEvent(new Event("change"));
  runStatus.textContent = "Map rates selected. Run the simulation to apply them.";
});
window.addEventListener("hashchange", updateLandscape);
window.addEventListener("resize", updateLandscape);
syncLandscapeMode();
updateLandscape();

const splitQtlMarker = $("#split-qtl-marker");

function renderSplitQtlPlot() {
  $("#split-qtl-results").hidden = !latest.qtls.length;
  splitQtlMarker.innerHTML = latest.qtls.map(({ locus, optimum }) =>
    '<option value="' + locus + '">SNP ' + (locus + 1) + ' · optimum ' + optimum + ' °C</option>').join("");
  drawSplitQtlPlot();
}

function drawSplitQtlPlot() {
  if ($("#simulate").hidden || !latest?.qtls.length) return;
  const { tracedGenerations, trajectories, settings } = latest;
  const checkpointCount = tracedGenerations.length;
  const locus = Number(splitQtlMarker.value);
  const marker = latest.qtls.find((qtl) => qtl.locus === locus);
  const { context: ctx, width, height } = canvasFrame($("#split-qtl-plot"));
  const left = 43, right = width - 18, top = 23, bottom = height - 33;
  const x = (generation) => left + generation / (settings.generations || 1) * (right - left);
  const y = (frequency) => bottom - frequency * (bottom - top);
  ctx.fillStyle = "#294740";
  ctx.fillText("Alternate allele frequency", left, 14);
  for (const frequency of [0, 0.25, 0.5, 0.75, 1]) {
    ctx.fillText(frequency.toFixed(2), 3, y(frequency) + 4);
    ctx.strokeStyle = "#dce5dc";
    ctx.beginPath(); ctx.moveTo(left, y(frequency)); ctx.lineTo(right, y(frequency)); ctx.stroke();
  }
  ctx.fillText("0", left, bottom + 19);
  ctx.fillText("Generation " + settings.generations, right - 90, bottom + 19);
  const legend = settings.landscape.stands.map((stand, population) => {
    const start = (population * settings.loci + locus) * checkpointCount;
    const final = trajectories[start + checkpointCount - 1] / (2 * settings.n);
    ctx.strokeStyle = ctx.fillStyle = colors[population];
    ctx.lineWidth = 2;
    ctx.beginPath();
    tracedGenerations.forEach((g, i) => {
      const px = x(g), py = y(trajectories[start + i] / (2 * settings.n));
      if (i === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    });
    ctx.stroke();
    ctx.beginPath(); ctx.arc(x(settings.generations), y(final), 3, 0, Math.PI * 2); ctx.fill();
    return [population, "Stand " + populationName(population) + " · " + stand.temperature.toFixed(1) +
      " °C · final " + final.toFixed(2)];
  });
  $("#split-qtl-note").textContent = "The alternate allele is favored within 3 °C of its " +
    marker.optimum + " °C optimum when selection is enabled.";
  drawLineLegend($("#split-qtl-key"), legend, false);
}
splitQtlMarker.addEventListener("change", drawSplitQtlPlot);
window.addEventListener("hashchange", drawSplitQtlPlot);
window.addEventListener("resize", drawSplitQtlPlot);
