"use strict";

const sketchFrequencyCanvases = all("[data-sketch-locus]");
const sketchMetricCanvas = $("#sketch-metrics");
const sketchScope = $("#sketch-scope");
const frequencySeries = [["a", "Population A"], ["b", "Population B"]];
const startPaths = [
  [[0.50, 0.50], [0.42, 0.57], [0.35, 0.65], [0.27, 0.73], [0.20, 0.80]],
  [[0.10, 0.10], [0.09, 0.12], [0.08, 0.13], [0.06, 0.14], [0.05, 0.15]],
  [[0.50, 0.50], [0.55, 0.47], [0.50, 0.54], [0.47, 0.56], [0.50, 0.50]]
];
const checkpointSpacing = 10;
const sketchGenerations = (startPaths[0].length - 1) * checkpointSpacing;
let sketchPaths = copySketchPaths();
let draggedCheckpoint = null;

drawLineLegend($("#sketch-frequency-legend"), frequencySeries, false);
drawLineLegend($("#sketch-legend"), chartTypes.metrics.series);

function copySketchPaths() {
  return startPaths.map((locus) => locus.map((pair) => [...pair]));
}

function sketchModel(path) {
  return Array.from({ length: sketchGenerations + 1 }, (_, generation) => {
    const start = Math.min(path.length - 2, Math.floor(generation / checkpointSpacing));
    const fraction = (generation - start * checkpointSpacing) / checkpointSpacing;
    const [a, b] = path[start].map((p, group) => p + fraction * (path[start + 1][group] - p));
    const pooled = (a + b) / 2;
    return { a, b, hs: a * (1 - a) + b * (1 - b), ht: 2 * pooled * (1 - pooled) };
  });
}

function sketchMetricRows(loci, scope) {
  const selected = scope === "all" ? loci : [loci[Number(scope)]];
  return selected[0].map((_, generation) => {
    const hs = selected.reduce((sum, locus) => sum + locus[generation].hs, 0) / selected.length;
    const ht = selected.reduce((sum, locus) => sum + locus[generation].ht, 0) / selected.length;
    return differentiation(hs, ht, 2, 200);
  });
}

function sketchGeometry(width, height, min) {
  const left = 40, right = width - 18, top = 23, bottom = height - 33;
  const x = (generation) => left + generation / sketchGenerations * (right - left);
  const y = (value) => bottom - (value - min) / (1 - min) * (bottom - top);
  return { left, right, top, bottom, x, y };
}

function drawSketch(canvas, rows, series, min, title) {
  const { context: ctx, width, height } = canvasFrame(canvas);
  const { left, right, bottom, x, y } = sketchGeometry(width, height, min);
  ctx.fillStyle = "#294740";
  ctx.fillText(title, left, 15);
  for (let tenth = Math.round(min * 10); tenth <= 10; tenth += 1) {
    const tick = tenth / 10;
    ctx.fillText(tick.toFixed(1), 3, y(tick) + 4);
    ctx.strokeStyle = "#dce5dc";
    ctx.beginPath();
    ctx.moveTo(left, y(tick));
    ctx.lineTo(right, y(tick));
    ctx.stroke();
  }
  ctx.textAlign = "center";
  for (let generation = 0; generation <= sketchGenerations; generation += checkpointSpacing) {
    ctx.fillText(generation, x(generation), bottom + 15);
  }
  ctx.fillText("Generation", (left + right) / 2, height - 4);
  series.forEach(([key], i) => {
    ctx.strokeStyle = ctx.fillStyle = colors[i];
    ctx.lineWidth = 2;
    if (canvas === sketchMetricCanvas) ctx.setLineDash(linePatterns[i]);
    ctx.beginPath();
    let connected = false;
    rows.forEach((row, generation) => {
      if (row[key] === null) {
        connected = false;
        return;
      }
      const point = [x(generation), y(row[key])];
      if (connected) ctx.lineTo(...point);
      else ctx.moveTo(...point);
      connected = true;
    });
    ctx.stroke();
    ctx.setLineDash([]);
    if (canvas !== sketchMetricCanvas) {
      for (let generation = 0; generation <= sketchGenerations; generation += checkpointSpacing) {
        ctx.beginPath();
        ctx.arc(x(generation), y(rows[generation][key]), 5, 0, 2 * Math.PI);
        ctx.fill();
      }
    }
  });
}

function renderMetricSketch() {
  if ($("#measure").hidden) return;
  const loci = sketchPaths.map(sketchModel);
  sketchFrequencyCanvases.forEach((canvas, i) =>
    drawSketch(canvas, loci[i], frequencySeries, 0, "SNP " + (i + 1) + " · alternate frequency"));
  const rows = sketchMetricRows(loci, sketchScope.value);
  const title = sketchScope.value === "all" ? "All three SNPs combined" : "SNP " + (Number(sketchScope.value) + 1);
  drawSketch(sketchMetricCanvas, rows, chartTypes.metrics.series, -0.1, title);
  const final = rows.at(-1);
  $("#sketch-final").textContent = "Generation " + sketchGenerations + " · " +
    chartTypes.metrics.series.map(([key, title]) => title + " " + display(final[key])).join(" · ");
}

const sketchChallengeFeedback = $("#sketch-challenge-feedback");

function refreshEditedSketch() {
  sketchChallengeFeedback.textContent = "";
  renderMetricSketch();
}

$("#reset-sketch").addEventListener("click", () => {
  sketchPaths = copySketchPaths();
  refreshEditedSketch();
});

$("#restore-sketch-snp1").addEventListener("click", () => {
  sketchPaths[0] = startPaths[0].map((pair) => [...pair]);
  refreshEditedSketch();
});

function sketchChallengeResult() {
  const fst = sketchMetricRows(sketchPaths.map(sketchModel), "all").at(-1).fst;
  const original = sketchPaths[0].every((pair, i) =>
    pair.every((frequency, j) => frequency === startPaths[0][i][j]));
  return { fst, original, passed: original && fst !== null && fst < .23 };
}

$("#check-sketch-challenge").addEventListener("click", () => {
  const { fst, original, passed } = sketchChallengeResult();
  const reading = "Combined Hudson Fₛₜ at generation 40: " + display(fst) + ".";
  if (passed) {
    markPracticalTask("sketch");
    sketchChallengeFeedback.textContent = "✓ Challenge completed. " + reading;
  } else {
    sketchChallengeFeedback.textContent = reading + (original ? " The target is below 0.23."
      : " SNP 1 has changed. Restore its original path before checking again.");
  }
});

function attachSketchTooltip(canvas, series, min, getRows) {
  const tooltip = document.createElement("output");
  tooltip.className = "sketch-tooltip";
  tooltip.hidden = true;
  canvas.after(tooltip);
  canvas.addEventListener("pointermove", (event) => {
    const rect = canvas.getBoundingClientRect();
    const { left, right, top, bottom } = sketchGeometry(rect.width, rect.height, min);
    const x = event.clientX - rect.left;
    const y = event.clientY - rect.top;
    if (x < left - 5 || x > right + 5 || y < top - 5 || y > bottom + 5) {
      tooltip.hidden = true;
      return;
    }
    const generation = draggedCheckpoint?.canvas === canvas
      ? draggedCheckpoint.i * checkpointSpacing
      : Math.max(0, Math.min(sketchGenerations, Math.round((x - left) * sketchGenerations / (right - left))));
    const row = getRows()[generation];
    tooltip.textContent = ["Generation " + generation, ...series.map(([key, label]) =>
      label + "  " + display(row[key]))].join("\n");
    tooltip.style.left = Math.max(0, Math.min(x + 12, rect.width - 155)) + "px";
    tooltip.style.top = Math.max(0, y - 96) + "px";
    tooltip.hidden = false;
  });
  canvas.addEventListener("pointerleave", () => { tooltip.hidden = true; });
}

function sketchPointer(canvas, event) {
  const rect = canvas.getBoundingClientRect();
  return { px: event.clientX - rect.left, py: event.clientY - rect.top,
    geometry: sketchGeometry(rect.width, rect.height, 0) };
}

sketchFrequencyCanvases.forEach((canvas, locus) => {
  canvas.addEventListener("pointerdown", (event) => {
    const { px, py, geometry } = sketchPointer(canvas, event);
    let nearest = 16;
    sketchPaths[locus].forEach((pair, i) => pair.forEach((frequency, group) => {
      const distance = Math.hypot(px - geometry.x(i * checkpointSpacing), py - geometry.y(frequency));
      if (distance < nearest) {
        nearest = distance;
        draggedCheckpoint = { canvas, i, group };
      }
    }));
    if (draggedCheckpoint?.canvas === canvas) canvas.setPointerCapture(event.pointerId);
  });
  canvas.addEventListener("pointermove", (event) => {
    if (draggedCheckpoint?.canvas !== canvas) return;
    const { py, geometry: { top, bottom } } = sketchPointer(canvas, event);
    const frequency = Number(Math.max(0, Math.min(1, (bottom - py) / (bottom - top))).toFixed(2));
    const { i, group } = draggedCheckpoint;
    sketchPaths[locus][i][group] = frequency;
    refreshEditedSketch();
  });
  canvas.addEventListener("lostpointercapture", () => { draggedCheckpoint = null; });
  attachSketchTooltip(canvas, frequencySeries, 0, () => sketchModel(sketchPaths[locus]));
});
attachSketchTooltip(sketchMetricCanvas, chartTypes.metrics.series, -0.1,
  () => sketchMetricRows(sketchPaths.map(sketchModel), sketchScope.value));
sketchScope.addEventListener("change", renderMetricSketch);
window.addEventListener("hashchange", renderMetricSketch);
window.addEventListener("resize", renderMetricSketch);
renderMetricSketch();
