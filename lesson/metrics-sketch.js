"use strict";

const sketchFrequencyCanvas = $("#sketch-frequencies");
const sketchMetricCanvas = $("#sketch-metrics");
const frequencySeries = [["a", "Population A"], ["b", "Population B"]];
const startPaths = [[0.50, 0.50], [0.55, 0.44], [0.63, 0.38], [0.71, 0.32], [0.8, 0.25]];
const checkpointSpacing = 10;
const sketchGenerations = (startPaths.length - 1) * checkpointSpacing;
let sketchPaths = startPaths.map((row) => [...row]);
let draggedCheckpoint = null;

drawLineLegend($("#sketch-frequency-legend"), frequencySeries, false);
drawLineLegend($("#sketch-legend"), chartTypes.metrics.series);

function sketchModel() {
  return Array.from({ length: sketchGenerations + 1 }, (_, generation) => {
    const start = Math.min(sketchPaths.length - 2, Math.floor(generation / checkpointSpacing));
    const fraction = (generation - start * checkpointSpacing) / checkpointSpacing;
    const [a, b] = sketchPaths[start].map((p, group) =>
      p + fraction * (sketchPaths[start + 1][group] - p));
    const pooled = (a + b) / 2;
    const hs = a * (1 - a) + b * (1 - b);
    const ht = 2 * pooled * (1 - pooled);
    return { a, b, ...differentiation(hs, ht, 2, 200) };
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
    if (canvas === sketchFrequencyCanvas) {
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
  const rows = sketchModel();
  drawSketch(sketchFrequencyCanvas, rows, frequencySeries, 0, "Alternate-allele frequencies");
  drawSketch(sketchMetricCanvas, rows, chartTypes.metrics.series, -0.1, "Differentiation");
  const final = rows.at(-1);
  $("#sketch-final").textContent = "Generation " + sketchGenerations + " · " +
    chartTypes.metrics.series.map(([key, title]) => title + " " + display(final[key])).join(" · ");
}

$("#reset-sketch").addEventListener("click", () => {
  sketchPaths = startPaths.map((row) => [...row]);
  renderMetricSketch();
});

function attachSketchTooltip(canvas, series, min) {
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
    const generation = canvas === sketchFrequencyCanvas && draggedCheckpoint
      ? draggedCheckpoint.i * checkpointSpacing
      : Math.max(0, Math.min(sketchGenerations, Math.round((x - left) * sketchGenerations / (right - left))));
    const row = sketchModel()[generation];
    tooltip.textContent = ["Generation " + generation, ...series.map(([key, label]) =>
      label + "  " + display(row[key]))].join("\n");
    tooltip.style.left = Math.max(0, Math.min(x + 12, rect.width - 155)) + "px";
    tooltip.style.top = Math.max(0, y - 96) + "px";
    tooltip.hidden = false;
  });
  canvas.addEventListener("pointerleave", () => { tooltip.hidden = true; });
}

function sketchPointer(event) {
  const rect = sketchFrequencyCanvas.getBoundingClientRect();
  return { px: event.clientX - rect.left, py: event.clientY - rect.top,
    geometry: sketchGeometry(rect.width, rect.height, 0) };
}

sketchFrequencyCanvas.addEventListener("pointerdown", (event) => {
  const { px, py, geometry } = sketchPointer(event);
  let nearest = 16;
  sketchPaths.forEach((pair, i) => pair.forEach((frequency, group) => {
    const distance = Math.hypot(px - geometry.x(i * checkpointSpacing), py - geometry.y(frequency));
    if (distance < nearest) {
      nearest = distance;
      draggedCheckpoint = { i, group };
    }
  }));
  if (draggedCheckpoint) sketchFrequencyCanvas.setPointerCapture(event.pointerId);
});

sketchFrequencyCanvas.addEventListener("pointermove", (event) => {
  if (!draggedCheckpoint) return;
  const { py, geometry: { top, bottom } } = sketchPointer(event);
  const frequency = Number(Math.max(0, Math.min(1, (bottom - py) / (bottom - top))).toFixed(2));
  const { i, group } = draggedCheckpoint;
  sketchPaths[i][group] = frequency;
  renderMetricSketch();
});

sketchFrequencyCanvas.addEventListener("lostpointercapture", () => { draggedCheckpoint = null; });
attachSketchTooltip(sketchFrequencyCanvas, frequencySeries, 0);
attachSketchTooltip(sketchMetricCanvas, chartTypes.metrics.series, -0.1);
window.addEventListener("hashchange", renderMetricSketch);
window.addEventListener("resize", renderMetricSketch);
renderMetricSketch();
