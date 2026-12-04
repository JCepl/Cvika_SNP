"use strict";

const $ = (selector) => document.querySelector(selector);
const all = (selector) => [...document.querySelectorAll(selector)];
const storageKey = "cvika-snp-runs-v1";
const practicalTasks = {
  bridge: { storage: "cvika-snp-bridge-task-v1", label: "Connect populations 100 km apart" },
  sketch: { storage: "cvika-snp-sketch-task-v1", label: "Three-SNP differentiation challenge" },
  object: { storage: "cvika-snp-pca-unlocked-v1", label: "PCA object challenge" },
  split: { storage: "cvika-snp-split-task-v2", label: "Three-population PCA and DAPC" },
  blast: { storage: "cvika-snp-blast-task-v1", label: "Radiata pine BLAST" }
};
const learner = $("#learner");
let savedRuns = [];

try {
  const saved = JSON.parse(localStorage.getItem(storageKey) ||
    localStorage.getItem("cvika-snp-worksheet-v1") || "{}");
  learner.value = saved.learner || "";
  savedRuns = Array.isArray(saved.runs) ? saved.runs : [];
} catch {
  $("#save-status").textContent = "Local storage unavailable. Export before closing this page.";
}

function saveRuns() {
  try {
    localStorage.setItem(storageKey, JSON.stringify({
      learner: learner.value, runs: savedRuns
    }));
  } catch {
    $("#save-status").textContent = "Local storage unavailable. Export before closing this page.";
  }
}

learner.addEventListener("input", saveRuns);

function markPracticalTask(task, save = true) {
  const { storage, label } = practicalTasks[task];
  $("#" + task + "-task-status").textContent = "✓ " + label;
  if (save) {
    try { localStorage.setItem(storage, "true"); } catch { /* The tick still works on this page. */ }
  }
}

for (const [task, { storage }] of Object.entries(practicalTasks)) {
  try {
    if (localStorage.getItem(storage) === "true") markPracticalTask(task, false);
  } catch { /* Local storage may be unavailable for local files. */ }
}

function showStage() {
  const hash = location.hash.slice(1);
  const requested = hash === "gwas" ? "breeding-gwas" : hash;
  const stages = all(".stage");
  const current = stages.find((stage) => stage.id === requested) || stages[0];
  for (const stage of stages) stage.hidden = stage !== current;
  for (const link of all("nav a")) {
    if (link.hash === "#" + current.id) {
      link.setAttribute("aria-current", "step");
      const chapter = link.closest("details");
      if (chapter) chapter.open = true;
    }
    else link.removeAttribute("aria-current");
  }
  window.scrollTo(0, 0);
  if (current.id === "simulate") drawChart();
  if (current.id === "submit") showSavedRuns();
  return current;
}

// A reproducible uniform generator for the exact binomial sampler.
function seededRandom(seed) {
  let state = seed >>> 0;
  return () => {
    state = (state + 0x6D2B79F5) >>> 0;
    let value = Math.imul(state ^ (state >>> 15), state | 1);
    value ^= value + Math.imul(value ^ (value >>> 7), value | 61);
    return ((value ^ (value >>> 14)) >>> 0) / 4294967296;
  };
}

// Marsaglia–Tsang gamma sampler. Both shapes used for the beta draw are >= 1.
function sampleGamma(shape, random) {
  const d = shape - 1 / 3;
  const c = 1 / Math.sqrt(9 * d);
  while (true) {
    const normal = Math.sqrt(-2 * Math.log1p(-random())) * Math.cos(2 * Math.PI * random());
    const root = 1 + c * normal;
    if (root <= 0) continue;
    const v = root ** 3;
    if (Math.log(random()) < 0.5 * normal ** 2 + d * (1 - v + Math.log(v))) return d * v;
  }
}

function binomial(copies, probability, random, splitAt = 1000) {
  if (probability <= 0) return 0;
  if (probability >= 1) return copies;
  if (probability > 0.5) return copies - binomial(copies, 1 - probability, random, splitAt);
  if (copies > splitAt && copies * probability >= 32) {
    // A binomial count is the number of uniform draws below probability.
    // Draw the middle order statistic (a beta variate), then count on one side.
    const middle = Math.ceil(copies / 2);
    const below = sampleGamma(middle, random);
    const above = sampleGamma(copies + 1 - middle, random);
    const split = below / (below + above);
    if (split <= probability) {
      return middle + binomial(copies - middle, (probability - split) / (1 - split), random, splitAt);
    }
    return binomial(middle - 1, probability / split, random, splitAt);
  }
  let count = 0;
  // At low probabilities, skip directly to each success using geometric gaps.
  if (probability < 0.1) {
    const logFailure = Math.log1p(-probability);
    for (let position = 0; ; count += 1) {
      position += 1 + Math.floor(Math.log1p(-random()) / logFailure);
      if (position > copies) return count;
    }
  }
  for (let copy = 0; copy < copies; copy += 1) count += random() < probability;
  return count;
}

function differentiation(hs, ht, populations, copies) {
  const difference = Math.max(0, ht - hs);
  const gst = ht > 0 ? difference / ht : null;
  // Ht also includes draws from the same population. Remove those to get Hb.
  const hb = (populations * ht - hs) / (populations - 1);
  const fst = hb > 0 ? 1 - (hs * copies / (copies - 1)) / hb : null;
  const gstMax = (populations - 1) * (1 - hs) / (populations - 1 + hs);
  return { fst, gst, gstPrime: gst === null ? null : gst / gstMax,
    jost: populations / (populations - 1) * difference / (1 - hs) };
}

function* simulate({ n, loci, generations, mutation, migration, seed, populations, matrix, landscape, recordTrajectories = true }) {
  // Separate streams keep the zero and realistic-rate runs comparable if no flips occur.
  const drift = seededRandom(seed);
  const flips = seededRandom(seed ^ 0xA341316C);
  const copies = 2 * n;
  const starting = Array.from({ length: loci }, () =>
    Math.max(1, Math.round(copies * (0.1 + 0.4 * drift()))));
  const counts = Array.from({ length: populations }, () => [...starting]);
  const frequencies = new Array(populations);
  const incoming = matrix?.map((row, dest) => row.flatMap((rate, source) =>
    source !== dest && rate > 0 ? [[source, rate]] : []));
  const local = incoming?.map((sources) => 1 - sources.reduce((sum, [, rate]) => sum + rate, 0));
  const qtls = landscape?.qtls ?? teachingQtl(loci);
  const splitAt = landscape?.qtls?.some((qtl) => qtl.precipitation !== undefined) ? 80 : 1000;
  const effects = new Map();
  if (landscape?.selection > 0) {
    for (const qtl of qtls) effects.set(qtl.locus,
      landscape.stands.map((stand) => qtl.precipitation === undefined
        ? standQtlEffect(qtl, stand, landscape)
        : landscape.selection * Math.max(-1, 1 - Math.abs(stand.precipitation - qtl.precipitation) / 80)));
  }
  const rows = [];
  // Keep every locus. For very large runs, subsample generations for the line plot.
  const stride = Math.max(1, Math.ceil(generations /
    (Math.floor(6_000_000 / (loci * populations)) - 1)));
  const tracedGenerations = [];
  for (let g = 0; g < generations; g += stride) tracedGenerations.push(g);
  tracedGenerations.push(generations);
  if (generations > 100 && !tracedGenerations.includes(100)) {
    tracedGenerations.splice(tracedGenerations.findIndex((g) => g > 100), 0, 100);
  }
  if (!recordTrajectories) tracedGenerations.length = 0;
  const trajectories = new Uint16Array(tracedGenerations.length * loci * populations);
  let traceIndex = 0;
  let mutations = 0;
  const totalLoci = (generations + 1) * loci;
  let processed = 0;

  for (let generation = 0; generation <= generations; generation += 1) {
    const first = counts.map((population) => population[0] / copies);
    let hs = 0;
    let ht = 0;
    for (let locus = 0; locus < loci; locus += 1) {
      // Hand control back to the caller frequently, even with large populations.
      if (processed > 0 && processed % 8 === 0) {
        yield Math.floor(100 * processed / totalLoci);
      }
      processed += 1;
      let totalFrequency = 0;
      for (let pop = 0; pop < populations; pop += 1) {
        const frequency = counts[pop][locus] / copies;
        if (generation === tracedGenerations[traceIndex]) {
          trajectories[(pop * loci + locus) * tracedGenerations.length + traceIndex] = counts[pop][locus];
        }
        frequencies[pop] = frequency;
        totalFrequency += frequency;
        hs += 2 * frequency * (1 - frequency);
      }
      const pooled = totalFrequency / populations;
      ht += 2 * pooled * (1 - pooled);

      if (generation === generations) continue;
      const localEffects = effects.get(locus);
      for (let dest = 0; dest < populations; dest += 1) {
        const own = frequencies[dest];
        let gameteFrequency;
        if (incoming) {
          gameteFrequency = local[dest] * own;
          for (const [source, rate] of incoming[dest]) gameteFrequency += rate * frequencies[source];
        } else {
          gameteFrequency = (1 - migration) * own + migration * (totalFrequency - own) / (populations - 1);
        }
        const selected = localEffects ? viabilityFrequency(gameteFrequency, localEffects[dest]) : gameteFrequency;
        const sampled = binomial(copies, selected, drift, splitAt);
        const gains = binomial(copies - sampled, mutation, flips);
        const losses = binomial(sampled, mutation, flips);
        mutations += gains + losses;
        counts[dest][locus] = sampled + gains - losses;
      }
    }

    hs /= loci * populations;
    ht /= loci;
    rows.push({ first, hs, ht, ...differentiation(hs, ht, populations, copies) });
    if (generation === tracedGenerations[traceIndex]) traceIndex += 1;
  }
  return { rows, trajectories, tracedGenerations, mutations, counts, qtls,
    expected: populations * copies * loci * generations * mutation };
}

const form = $("#simulation");
const populationInput = form.elements.populations;
const modeInput = form.elements.migrationMode;
const overallInput = form.elements.migration;
const pairwise = $("#pairwise-migration");
const pairRates = new Map();
const populationName = (index) => String.fromCharCode(65 + index);
const pairKey = (dest, source) => dest + ":" + source;
let matrixSize = 0;
let latest = null;
let chartType = "all";
let generationShown = 0;
const canvas = $("#chart");
const chartTypes = {
  all: { label: "Alternate-allele frequencies across all SNPs" },
  trace: { label: "Alternate-allele frequency" },
  metrics: { label: "Differentiation", series: [["fst", "Hudson Fₛₜ"], ["gst", "Gₛₜ"], ["gstPrime", "Hedrick G′ₛₜ"], ["jost", "Jost’s D"]] },
  diversity: { label: "Expected heterozygosity", series: [["hs", "Within populations (Hₛ)"], ["ht", "Pooled (Hₜ)"]] }
};
const colors = ["#146956", "#a94934", "#4d5091", "#24698c", "#835508", "#914370",
  "#2d7528", "#704d9e", "#8d3742", "#2c6e70", "#735846", "#536037"];
const linePatterns = [[], [6, 3], [2, 3], [9, 3, 2, 3]];

function drawLineLegend(container, series, dashed = true) {
  const scale = window.devicePixelRatio || 1;
  const entries = series.map(([, label], index) => {
    const entry = document.createElement("span");
    const sample = document.createElement("canvas");
    sample.className = "legend-line";
    sample.setAttribute("aria-hidden", "true");
    sample.width = 32 * scale;
    sample.height = 10 * scale;
    const ctx = sample.getContext("2d");
    ctx.scale(scale, scale);
    ctx.strokeStyle = colors[index];
    ctx.lineWidth = 2;
    ctx.setLineDash(dashed ? linePatterns[index % linePatterns.length] : []);
    ctx.beginPath();
    ctx.moveTo(0, 5);
    ctx.lineTo(32, 5);
    ctx.stroke();
    entry.append(sample, label);
    return entry;
  });
  container.replaceChildren(...entries);
}
const display = (number) => number === null ? "undefined" : number.toFixed(3);
const runStatus = $("#run-status");
const abortRun = $("#abort-run");
const runProgress = $("#run-progress");
let activeRun = null;
let trajectoryLayer = null;

function updateMigrationTotals() {
  for (const row of $("#migration-rows").rows) {
    const inputs = [...row.querySelectorAll("input")];
    const total = inputs.reduce((sum, input) => sum + Number(input.value), 0);
    const invalid = total > 1 + 1e-12;
    const totalCell = row.querySelector(".total");
    totalCell.textContent = (100 * total).toFixed(2) + "%";
    totalCell.classList.toggle("invalid-total", invalid);
    for (const input of inputs) {
      input.setCustomValidity(invalid ? "Incoming rates in this row must sum to 1 or less." : "");
      if (invalid) input.setAttribute("aria-invalid", "true");
      else input.removeAttribute("aria-invalid");
    }
  }
}

function renderMigrationMatrix(size) {
  matrixSize = size;
  const labels = Array.from({ length: size }, (_, i) => populationName(i));
  const head = labels.map((name) => '<th scope="col">From ' + name + '</th>').join("");
  $("#migration-head").innerHTML = '<tr><th scope="col">Destination</th>' + head +
    '<th scope="col">Total incoming</th></tr>';
  $("#migration-rows").innerHTML = labels.map((dest, i) => {
    const cells = labels.map((source, j) => i === j
      ? '<td class="self" aria-label="Local share is the remainder">—</td>'
      : '<td><input type="number" min="0" max="1" step="any" required data-pair="' +
        pairKey(i, j) + '" aria-label="Immigration from ' + source + ' to ' + dest + '"></td>');
    return '<tr><th scope="row">To ' + dest + '</th>' + cells.join("") + '<td class="total"></td></tr>';
  }).join("");
  for (const input of pairwise.querySelectorAll("input")) {
    input.value = pairRates.get(input.dataset.pair) ?? 0;
  }
  updateMigrationTotals();
}

function syncMigrationMode() {
  const usePairs = modeInput.value === "pairwise";
  const useOverall = modeInput.value === "overall";
  $("#overall-migration").hidden = !useOverall;
  $("#overall-help").hidden = !useOverall;
  overallInput.disabled = !useOverall;
  pairwise.hidden = !usePairs;
  const size = Number(populationInput.value);
  if (usePairs && populationInput.validity.valid && size !== matrixSize) renderMigrationMatrix(size);
  for (const control of pairwise.querySelectorAll("input, button")) control.disabled = !usePairs;
}

populationInput.addEventListener("input", syncMigrationMode);
modeInput.addEventListener("change", syncMigrationMode);
pairwise.addEventListener("input", (event) => {
  const input = event.target;
  pairRates.set(input.dataset.pair, input.value);
  updateMigrationTotals();
});
$("#fill-migration").addEventListener("click", () => {
  const overall = Number(overallInput.value);
  if (!populationInput.reportValidity() || overallInput.value === "" || overall < 0 || overall > 1) {
    runStatus.textContent = "Enter an overall immigration fraction from 0 to 1 before filling.";
    return;
  }
  const rate = overall / (matrixSize - 1);
  for (const input of pairwise.querySelectorAll("input")) {
    input.value = rate;
    pairRates.set(input.dataset.pair, input.value);
  }
  updateMigrationTotals();
  runStatus.textContent = "Filled from the overall rate. Run the simulation to apply these settings.";
});
syncMigrationMode();

function updateRunProgress(percent) {
  const wholePercent = Math.floor(percent);
  $("#simulation-progress").value = wholePercent;
  $("#simulation-percent").textContent = wholePercent + "%";
}

function endRun(message, completed = false) {
  const restoreFocus = document.activeElement === abortRun;
  clearTimeout(activeRun.timer);
  activeRun = null;
  abortRun.hidden = true;
  runProgress.hidden = !completed;
  for (const control of form.elements) control.disabled = false;
  syncMigrationMode();
  syncLandscapeMode();
  $("#save-run").disabled = latest === null;
  runStatus.textContent = message;
  const runButton = form.querySelector('[type="submit"]');
  if (completed) runButton.textContent = "Run again";
  if (restoreFocus) runButton.focus({ preventScroll: true });
}

form.addEventListener("input", () => {
  runStatus.textContent = "Settings changed. Run again to update the chart.";
});
function bridgeGeometry(stands) {
  const [a, b, ...others] = stands;
  const distance = distanceBetween(a, b);
  const x = b.x - a.x, y = b.y - a.y;
  const between = others.some((stand) => {
    const east = stand.x - a.x, north = stand.y - a.y;
    const along = (east * x + north * y) / (x * x + y * y);
    const offsetKm = Math.abs(east * y - north * x) / Math.hypot(x, y) * landscapeKmPerUnit;
    return along > 0 && along < 1 && offsetKm <= 15;
  });
  return { distance, between, atTarget: Math.abs(distance - 100) <= 1 };
}

function bridgeControlSettings(settings) {
  const { landscape, matrix } = settings;
  const { atTarget, between } = bridgeGeometry(landscape.stands);
  if (landscape.mode !== "spatial" || !matrix || !atTarget || !between) return null;
  if (!matrix.some((row) => row.some((rate) => rate > 0))) return null;
  return { ...settings, populations: 2, matrix: matrix.slice(0, 2).map((row) => row.slice(0, 2)),
    landscape: { ...landscape, stands: landscape.stands.slice(0, 2) }, recordTrajectories: false };
}

form.addEventListener("submit", (event) => {
  event.preventDefault();
  if (activeRun) return;
  if (latest && $("#advance-seed").checked && event.submitter === form.querySelector('[type="submit"]')) {
    const seed = form.elements.seed;
    seed.value = (Number(seed.value) + 1) >>> 0;
  }
  const settings = {};
  for (const name of ["populations", "n", "loci", "generations", "mutation", "seed"]) {
    settings[name] = Number(form.elements[name].value);
  }
  settings.landscape = readLandscape(settings.populations);
  if (modeInput.value === "overall") {
    settings.migration = Number(overallInput.value);
  } else if (modeInput.value === "spatial") {
    settings.matrix = distanceMigration(settings.landscape.stands, settings.landscape.peak, settings.landscape.scale);
  } else {
    settings.matrix = Array.from({ length: settings.populations }, (_, dest) =>
      Array.from({ length: settings.populations }, (_, source) =>
        dest === source ? 0 : Number(pairRates.get(pairKey(dest, source)) ?? 0)));
  }
  const migrationOn = settings.matrix
    ? settings.matrix.some((row) => row.some((rate) => rate > 0))
    : settings.migration > 0;
  const jobs = [{ key: "primary", settings, label: "Simulating selected settings…" }];
  if (migrationOn) jobs.push({
    key: "withoutMigration", settings: { ...settings, matrix: undefined, migration: 0 },
    label: "Simulating without migration…"
  });
  const bridgeControl = bridgeControlSettings(settings);
  if (bridgeControl) jobs.push({
    key: "withoutBridge", settings: bridgeControl, label: "Simulating A and B without intermediate populations…"
  });
  const results = {};
  let jobIndex = 0;
  const run = { simulation: simulate(settings), timer: null };
  activeRun = run;
  runStatus.textContent = jobs[0].label;
  updateRunProgress(0);
  runProgress.hidden = false;
  abortRun.hidden = false;
  for (const control of form.elements) control.disabled = control !== abortRun;
  abortRun.focus({ preventScroll: true });

  function advance() {
    if (activeRun !== run) return;
    try {
      // Work in short slices so local-file browsers can paint progress and handle Abort.
      const deadline = performance.now() + 10;
      let step;
      do {
        step = run.simulation.next();
      } while (!step.done && performance.now() < deadline);
      if (!step.done) {
        updateRunProgress((100 * jobIndex + step.value) / jobs.length);
        run.timer = setTimeout(advance, 0);
        return;
      }
      results[jobs[jobIndex].key] = step.value;
      jobIndex += 1;
      if (jobIndex < jobs.length) {
        const job = jobs[jobIndex];
        run.simulation = simulate(job.settings);
        runStatus.textContent = job.label;
        updateRunProgress(100 * jobIndex / jobs.length);
        run.timer = setTimeout(advance, 0);
        return;
      }
      latest = { settings, ...results.primary, noMigration: results.withoutMigration,
        noBridge: results.withoutBridge?.rows };
      document.dispatchEvent(new Event("simulation-complete"));
      generationShown = settings.generations;
      $("#chart-area").hidden = false;
      renderRun();
      updateRunProgress(100);
      endRun("Run complete · seed " + settings.seed, true);
    } catch (error) {
      console.error(error);
      endRun("Simulation failed. You can try running it again.");
    }
  }
  run.timer = setTimeout(advance, 0);
});

abortRun.addEventListener("click", () => {
  endRun(latest ? "Run aborted. The previous result is still shown." : "Run aborted.");
});

for (const button of all("[data-chart]")) {
  button.addEventListener("click", () => {
    chartType = button.dataset.chart;
    for (const tab of all("[data-chart]")) tab.setAttribute("aria-pressed", String(tab === button));
    drawChart();
  });
}

function drawChart() {
  if (!latest || $("#simulate").hidden) return;
  const { rows, settings } = latest;
  const { label } = chartTypes[chartType];
  const series = chartType === "trace" || chartType === "all"
    ? rows[0].first.map((_, i) => [i, "SNP 1 · Population " + populationName(i)])
    : chartTypes[chartType].series;
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  const scale = window.devicePixelRatio || 1;
  canvas.width = width * scale;
  canvas.height = height * scale;
  canvas.setAttribute("aria-label", label + " over " + settings.generations + " generations.");
  const ctx = canvas.getContext("2d");
  ctx.scale(scale, scale);
  ctx.font = "12px system-ui";
  const left = 44, right = width - 18, top = 26, bottom = height - 46;
  const x = (g) => settings.generations === 0 ? left : left + g * (right - left) / settings.generations;
  let yMax = chartType === "diversity" ? 0.5 : 1;
  let yMin = 0;
  let tick = yMax / 4;
  if (chartType === "metrics") {
    const lowest = Math.min(0, ...rows.map((row) => row.fst ?? 0));
    const highest = Math.max(0.01, ...rows.map((row) =>
      Math.max(row.fst ?? 0, row.gst ?? 0, row.gstPrime ?? 0, row.jost)));
    const target = (highest - lowest) / 5;
    const magnitude = 10 ** Math.floor(Math.log10(target));
    tick = [1, 2, 2.5, 5, 10].find((multiple) => multiple * magnitude >= target) * magnitude;
    yMax = Math.ceil(highest / tick) * tick;
    yMin = Math.floor(lowest / tick) * tick;
  }
  const y = (value) => bottom - (value - yMin) * (bottom - top) / (yMax - yMin);

  ctx.fillStyle = "#294740";
  ctx.fillText(label, left, 16);
  const yTicks = Array.from({ length: Math.round((yMax - yMin) / tick) + 1 },
    (_, i) => yMin + i * tick);
  const decimals = tick < 0.01 ? 3 : 2;
  for (const value of yTicks) {
    ctx.beginPath();
    ctx.strokeStyle = "#dfe7df";
    ctx.moveTo(left, y(value));
    ctx.lineTo(right, y(value));
    ctx.stroke();
    ctx.fillText((Math.abs(value) < 1e-12 ? 0 : value).toFixed(decimals), 5, y(value) + 4);
  }
  const ticks = new Set(Array.from({ length: 5 }, (_, i) => Math.round(settings.generations * i / 4)));
  ctx.textAlign = "center";
  for (const g of ticks) ctx.fillText(g, x(g), bottom + 18);
  ctx.fillText("Generation", (left + right) / 2, height - 8);
  if (chartType === "all") {
    ctx.drawImage(drawTrajectories(x, y, scale), 0, 0, width, height);
  }
  ctx.beginPath();
  ctx.strokeStyle = "#aebfb4";
  ctx.moveTo(x(generationShown), top);
  ctx.lineTo(x(generationShown), bottom);
  ctx.stroke();

  drawLineLegend($("#chart-key"), series);
  series.forEach(([key], index) => {
    const color = colors[index];
    ctx.strokeStyle = color;
    ctx.fillStyle = color;
    ctx.lineWidth = 2;
    ctx.setLineDash(linePatterns[index % linePatterns.length]);
    ctx.beginPath();
    let connected = false;
    rows.forEach((row, g) => {
      const value = chartType === "trace" || chartType === "all" ? row.first[key] : row[key];
      if (value === null) connected = false;
      else {
        if (connected) ctx.lineTo(x(g), y(value));
        else ctx.moveTo(x(g), y(value));
        connected = true;
      }
    });
    ctx.stroke();
    ctx.setLineDash([]);
    const row = rows[generationShown];
    const value = chartType === "trace" || chartType === "all" ? row.first[key] : row[key];
    if (value !== null) {
      ctx.beginPath();
      ctx.arc(x(generationShown), y(value), 3.5, 0, Math.PI * 2);
      ctx.fill();
    }
  });
}

function drawTrajectories(x, y, scale) {
  if (trajectoryLayer?.run === latest && trajectoryLayer.canvas.width === canvas.width &&
      trajectoryLayer.canvas.height === canvas.height) return trajectoryLayer.canvas;
  const layer = document.createElement("canvas");
  layer.width = canvas.width;
  layer.height = canvas.height;
  const ctx = layer.getContext("2d");
  ctx.scale(scale, scale);
  const { trajectories, tracedGenerations, settings } = latest;
  const { loci, populations, n } = settings;
  const samples = tracedGenerations.length;
  const xPositions = tracedGenerations.map(x);
  ctx.lineWidth = 0.62;
  ctx.globalAlpha = Math.max(0.018, Math.min(0.30, 2 / Math.sqrt(loci * populations)));
  for (let pop = 0; pop < populations; pop += 1) {
    ctx.strokeStyle = ctx.fillStyle = colors[pop];
    for (let locus = 0; locus < loci; locus += 1) {
      const start = (pop * loci + locus) * samples;
      const firstY = y(trajectories[start] / (2 * n));
      if (samples === 1) {
        ctx.fillRect(xPositions[0] - 1, firstY - 0.5, 2, 1);
        continue;
      }
      ctx.beginPath();
      ctx.moveTo(xPositions[0], firstY);
      for (let i = 1; i < samples; i += 1) {
        ctx.lineTo(xPositions[i], y(trajectories[start + i] / (2 * n)));
      }
      ctx.stroke();
    }
  }
  trajectoryLayer = { run: latest, canvas: layer };
  return layer;
}

function pairwiseDifferentiation(run, checkpoint) {
  const { trajectories, tracedGenerations, settings } = run;
  const { loci, populations, n } = settings;
  const copies = 2 * n;
  const checkpoints = tracedGenerations.length;
  const matrix = Array.from({ length: populations }, () => Array(populations).fill(null));
  for (let i = 0; i < populations; i += 1) {
    for (let j = i + 1; j < populations; j += 1) {
      let hs = 0;
      let ht = 0;
      for (let locus = 0; locus < loci; locus += 1) {
        const a = trajectories[(i * loci + locus) * checkpoints + checkpoint] / copies;
        const b = trajectories[(j * loci + locus) * checkpoints + checkpoint] / copies;
        const mean = (a + b) / 2;
        hs += a * (1 - a) + b * (1 - b);
        ht += 2 * mean * (1 - mean);
      }
      matrix[i][j] = matrix[j][i] = differentiation(hs / loci, ht / loci, 2, copies);
    }
  }
  return matrix;
}

function heatmapCard(title, matrix, max, digits, unit = "") {
  const size = matrix.length;
  const names = matrix.map((_, i) => populationName(i));
  const headings = names.map((name) => '<span class="heatmap-label">' + name + '</span>').join("");
  const tiles = matrix.map((row, i) => '<span class="heatmap-label">' + names[i] + '</span>' +
    row.map((value, j) => {
      const reading = value === null ? "—" : value.toFixed(digits);
      const strength = value === null ? 0 : Math.min(1, Math.abs(value) / max);
      const color = value === null ? "#edf0ed" :
        "hsl(" + (value < 0 ? 20 : 165) + " 42% " + (96 - 59 * strength) + "%)";
      const description = title + " · " + names[i] + "–" + names[j] + " · " +
        (value === null ? "unavailable" : reading + unit);
      return '<span class="heatmap-cell" data-reading="' + description + '" title="' + description +
        '" style="background:' + color + ';color:' + (strength > 0.69 ? "white" : "#1d332e") + '">' +
        reading + '</span>';
    }).join("")).join("");
  return '<figure class="heatmap-card"><figcaption>' + title + '</figcaption>' +
    '<div class="heatmap-grid" style="--population-count:' + size + '">' +
    '<span></span>' + headings + tiles + '</div><div class="heatmap-scale"><span>0' + unit +
    '</span><i></i><span>' + max.toFixed(digits) + unit + '</span></div></figure>';
}

const pairMetric = $("#pair-metric");
let pairTimer;
let pairSnapshot;
let pairPointer = null;

function renderPairMetric() {
  const { generation, matrix, zeroMigration } = pairSnapshot;
  const key = pairMetric.value;
  const chosen = matrix.map((row) => row.map((value) => value?.[key] ?? null));
  const control = zeroMigration.map((row) => row.map((value) => value?.[key] ?? null));
  const geneticMax = Math.max(0.01, ...[...chosen, ...control].flat().map((value) => Math.abs(value ?? 0)));
  const stands = latest.settings.landscape.stands;
  const distances = stands.map((a) => stands.map((b) => distanceBetween(a, b)));
  const distanceMax = Math.max(1, ...distances.flat());
  $("#pair-heatmaps").innerHTML =
    heatmapCard(latest.noMigration ? "With migration" : "Selected run · zero migration", chosen, geneticMax, 3) +
    heatmapCard("Without migration", control, geneticMax, 3) +
    heatmapCard("Geographic distance", distances, distanceMax, 1, " km");
  $("#pair-reading").textContent = pairMetric.selectedOptions[0].textContent + " · generation " + generation +
    " · genetic panels share a color scale. Orange indicates a negative estimate." +
    (!latest.noMigration ? " Migration is zero in the selected run, so both panels are identical." : "");
}

$("#pair-heatmaps").addEventListener("pointerover", (event) => {
  const reading = event.target.dataset.reading;
  if (reading) $("#pair-cell-reading").textContent = reading;
});
$("#pair-heatmaps").addEventListener("pointerleave", () => { $("#pair-cell-reading").textContent = ""; });

function pairCheckpoint() {
  const generations = latest.tracedGenerations;
  return generations.reduce((best, g, i) =>
    Math.abs(g - generationShown) < Math.abs(generations[best] - generationShown) ? i : best, 0);
}

function renderBridgeTask(run, generation, fst) {
  const output = $("#bridge-task-reading");
  const { distance, atTarget, between } = bridgeGeometry(run.settings.landscape.stands);
  const prefix = "A–B distance: " + distance.toFixed(1) + " km. ";
  if (!atTarget || !between) {
    output.textContent = prefix + (!atTarget ? "Aim for 100 km (±1 km). " : "") +
      (!between ? "Add a population within 15 km of the line segment between A and B." : "");
    return;
  }
  if (!run.noBridge) {
    output.textContent = prefix + "Run with distance-based migration above zero to generate the control.";
    return;
  }
  const control = run.noBridge[generation].fst;
  const passed = fst !== null && fst < .2 && control !== null && control >= .2;
  output.textContent = (passed ? "✓ Challenge completed. " : "") + prefix + "Generation " + generation +
    " · A–B Hudson Fₛₜ " + display(fst) + " with intermediate populations · " +
    display(control) + " with A and B alone.";
  if (passed) markPracticalTask("bridge");
}

function readPairGeneration() {
  const index = pairCheckpoint();
  const generation = latest.tracedGenerations[index];
  const matrix = pairwiseDifferentiation(latest, index);
  const zeroMigration = latest.noMigration
    ? pairwiseDifferentiation({ settings: latest.settings, ...latest.noMigration }, index)
    : matrix;
  pairSnapshot = { generation, matrix, zeroMigration };
  renderBridgeTask(latest, generation, matrix[0][1].fst);
  $("#pair-cell-reading").textContent = "";
  renderPairMetric();
}

function schedulePairGeneration() {
  clearTimeout(pairTimer);
  if (pairPointer === null) pairTimer = setTimeout(readPairGeneration, 300);
}

function endPairDrag(event) {
  if (event.pointerId !== pairPointer) return;
  pairPointer = null;
  if (latest.tracedGenerations[pairCheckpoint()] !== pairSnapshot.generation) {
    schedulePairGeneration();
  }
}
window.addEventListener("pointerup", endPairDrag);
window.addEventListener("pointercancel", endPairDrag);

pairMetric.addEventListener("change", renderPairMetric);

function renderPairDistances() {
  clearTimeout(pairTimer);
  const { tracedGenerations, settings } = latest;
  $("#pair-checkpoint-note").hidden = tracedGenerations.length === settings.generations + 1;
  readPairGeneration();

}

function renderRun() {
  const max = latest.settings.generations;
  const initial = Math.min(100, max);
  $("#run-summary").innerHTML =
    '<label for="generation">Read generation <output id="generation-value">' + initial + '</output></label>' +
    '<input id="generation" type="range" min="0" max="' + max + '" value="' + initial + '">' +
    '<p class="note">Allele flips across all populations: ' + latest.mutations + ' observed · ' +
    latest.expected.toPrecision(3) + ' expected</p>' +
    (latest.tracedGenerations.length < max + 1
      ? '<p class="note">The all-SNP plot displays ' + latest.tracedGenerations.length +
        ' generation checkpoints. Differentiation is calculated at every generation.</p>' : '');
  function readGeneration() {
    generationShown = Number($("#generation").value);
    $("#generation-value").value = generationShown;
    drawChart();
    drawMigrationComparison();
  }
  $("#generation").addEventListener("input", () => { readGeneration(); schedulePairGeneration(); });
  $("#generation").addEventListener("pointerdown", (event) => {
    pairPointer = event.pointerId;
    clearTimeout(pairTimer);
  });
  readGeneration();
  renderPairDistances();
  renderSplitQtlPlot();
  $("#migration-comparison").hidden = !latest.noMigration;
  drawMigrationComparison();
}
function drawMigrationComparison() {
  if ($("#simulate").hidden || !latest?.noMigration) return;
  const key = $("#migration-metric").value;
  const series = [latest.rows, latest.noMigration.rows];
  let min = 0, max = 0.01;
  for (const rows of series) {
    for (const row of rows) {
      for (const [metric] of chartTypes.metrics.series) {
        const value = row[metric];
        if (value !== null) {
          min = Math.min(min, value);
          max = Math.max(max, value);
        }
      }
    }
  }
  const { context: ctx, width, height } = canvasFrame($("#migration-plot"));
  const left = 44, right = width - 18, top = 18, bottom = height - 33;
  const last = latest.settings.generations;
  const x = (g) => left + g / (last || 1) * (right - left);
  const y = (v) => bottom - (v - min) / (max - min) * (bottom - top);
  ctx.fillStyle = "#294740";
  for (let i = 0; i <= 4; i += 1) {
    const value = min + i * (max - min) / 4;
    ctx.fillText(value.toFixed(2), 3, y(value) + 4);
    ctx.strokeStyle = "#dce5dc";
    ctx.beginPath(); ctx.moveTo(left, y(value)); ctx.lineTo(right, y(value)); ctx.stroke();
  }
  ctx.fillText("0", left, bottom + 19);
  ctx.fillText("Generation " + last, Math.max(left, right - 90), bottom + 19);
  series.forEach((rows, i) => {
    ctx.strokeStyle = ctx.fillStyle = colors[i];
    ctx.lineWidth = 2;
    ctx.setLineDash(linePatterns[i]);
    ctx.beginPath();
    let connected = false;
    rows.forEach((row, g) => {
      if (row[key] === null) connected = false;
      else {
        if (connected) ctx.lineTo(x(g), y(row[key]));
        else ctx.moveTo(x(g), y(row[key]));
        connected = true;
      }
    });
    ctx.stroke();
    ctx.setLineDash([]);
    const value = rows[generationShown][key];
    if (value !== null) {
      ctx.beginPath(); ctx.arc(x(generationShown), y(value), 4, 0, Math.PI * 2); ctx.fill();
    }
  });
  drawLineLegend($("#migration-legend"), [[key, "With migration"], [key, "Without migration"]]);
  $("#migration-reading").textContent = "Generation " + generationShown + " · with migration " +
    display(latest.rows[generationShown][key]) + " · without migration " +
    display(latest.noMigration.rows[generationShown][key]);
}

$("#migration-metric").addEventListener("change", drawMigrationComparison);
window.addEventListener("hashchange", drawMigrationComparison);
window.addEventListener("resize", drawMigrationComparison);
window.addEventListener("resize", drawChart);

function summarizeRun(run) {
  const { n, loci, generations, mutation, migration, seed, populations = 2, matrix, landscape } = run.settings;
  const spatial = landscape?.mode === "spatial";
  const routes = matrix?.flatMap((rates, dest) => rates.flatMap((rate, source) => {
    if (rate <= 0 || (spatial && source >= dest)) return [];
    return [populationName(source) + (spatial ? "↔" : "→") + populationName(dest) + "=" + rate.toPrecision(4)];
  }));
  const migrationSummary = routes ? (spatial ? "distance-based " : "pairwise ") +
    (routes.join(", ") || "0 on every route")
    : "overall " + migration;
  const temperature = landscape?.north === undefined
    ? "west/east=" + landscape?.west + "/" + landscape?.east
    : "north/south=" + landscape.north + "/" + landscape.south;
  const geography = landscape ? "; temperature " + temperature +
    " °C; selection=" + landscape.selection + "; stands (east/north km)=" +
    landscape.stands.map(({ x, y }, i) => populationName(i) + "=" + (x * landscapeKmPerUnit).toFixed(1) + "/" + (y * landscapeKmPerUnit).toFixed(1)).join(", ") : "";
  const dispersal = landscape?.mode === "spatial" ? "; maximum incoming=" + landscape.peak +
    "; dispersal scale=" + landscape.scale + " km" : "";
  const placements = landscape?.placedTrees?.length ? "; moved tree offsets (east/north km)=" +
    landscape.placedTrees.map(([key, offset]) => {
      const [stand, tree] = key.split(":").map(Number);
      return populationName(stand) + (tree + 1) + "=" + offset.x.toFixed(3) + "/" + offset.y.toFixed(3);
    }).join(", ") : "";
  const row = run.final;
  const fst = row.fst === undefined ? "" : "; final Hudson Fₛₜ=" + display(row.fst);
  return "N=" + n + " per population; populations=" + populations + "; loci=" + loci + "; generations=" + generations +
    "; mutation=" + mutation + "; migration=" + migrationSummary + "; seed=" + seed +
    fst + "; final Gₛₜ=" + display(row.gst) + "; G′ₛₜ=" + display(row.gstPrime) +
    "; D=" + display(row.jost) + "; Hₛ=" + display(row.hs) +
    "; flips=" + run.mutations + " observed / " + run.expected.toPrecision(3) + " expected" +
    geography + dispersal + placements;
}

$("#save-run").addEventListener("click", () => {
  if (!latest) return;
  const run = { settings: latest.settings, final: latest.rows.at(-1), mutations: latest.mutations, expected: latest.expected };
  if (!savedRuns.some((saved) => summarizeRun(saved) === summarizeRun(run))) savedRuns.push(run);
  saveRuns();
  runStatus.textContent = savedRuns.length + " run(s) saved.";
});

const figures = {
  "pca-start": ["divergence-03.png", "Simulated PCA at the split. Population labels were added after fitting."],
  "pca-final": ["divergence-04.png", "Simulated PCA after 200 generations of drift in the default R run."],
  "dapc-start": ["divergence-05.png", "Simulated DAPC at the split. Training accuracy 51.3%; holdout accuracy 40.0%. The vertical axis groups individuals by observed population."],
  "dapc-final": ["divergence-06.png", "Simulated DAPC at generation 200. Training and holdout accuracy both 100% in this run."],
  "spruce-map": ["spruce-01.png", "Czechia locator and a close-up of the northern spruce sampling area. Points show individual trees, colored by subgroup. Boundaries from RCzechia."],
  "spruce-pca": ["spruce-02.png", "PCA on centered spruce allele dosages. Compare the overlap and read the variation explained on each axis."],
  "spruce-dapc-tuned": ["spruce-dapc-tuned.png", "Held-out spruce individuals projected onto the DAPC model selected by cross-validation within training."],
  "rda-fit": ["spruce-04.png", "Fitted spruce RDA scores calculated from elevation, latitude, and longitude. Arrows show predictor directions."],
  "rda-observed": ["spruce-05.png", "Observed spruce SNP dosages projected onto the fitted RDA axes. Compare the spread with the fitted plot."]
};

for (const gallery of all("[data-gallery]")) {
  const buttons = [...gallery.querySelectorAll("[data-figure]")];
  function select(button) {
    const [image, caption] = figures[button.dataset.figure];
    const plot = gallery.querySelector("img");
    plot.src = "figures/" + image;
    plot.alt = caption;
    gallery.querySelector("figcaption").textContent = caption;
    for (const tab of buttons) tab.setAttribute("aria-pressed", String(tab === button));
  }
  for (const button of buttons) button.addEventListener("click", () => select(button));
  select(buttons[0]);
}

function showSavedRuns() {
  const runs = $("#saved-runs");
  runs.replaceChildren();
  for (const run of savedRuns) {
    const item = document.createElement("li");
    item.textContent = summarizeRun(run);
    runs.append(item);
  }
  if (savedRuns.length === 0) {
    const item = document.createElement("li");
    item.textContent = "Use “Save run” in the simulator to add a run.";
    runs.append(item);
  }
}

function csvCell(value) {
  // Preserve multiline run logs and keep team IDs from becoming formulas.
  const safe = /^[\s]*[=+\-@]/.test(value) ? "'" + value : value;
  return '"' + safe.replaceAll('"', '""') + '"';
}

$("#download").addEventListener("click", () => {
  const student = learner.value.trim();
  if (!student) {
    learner.focus();
    learner.setCustomValidity("Enter a student or team ID for the exported row.");
    learner.reportValidity();
    learner.setCustomValidity("");
    return;
  }
  const headers = ["student_or_team", "saved_simulation_runs"];
  const row = [student, savedRuns.map(summarizeRun).join("\n")];
  const csv = [headers, row].map((line) => line.map(csvCell).join(";")).join("\r\n") + "\r\n";
  const url = URL.createObjectURL(new Blob(["\uFEFF", csv], { type: "text/csv;charset=utf-8" }));
  const link = document.createElement("a");
  link.href = url;
  link.download = "snp-lab-" + (student.replace(/[^\w-]/g, "-") || "worksheet") + ".csv";
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
  $("#export-status").textContent = "Worksheet downloaded.";
});

window.addEventListener("hashchange", () => {
  const stage = showStage();
  const heading = stage.querySelector("h1, h2");
  heading.tabIndex = -1;
  heading.focus({ preventScroll: true });
});
showStage();
