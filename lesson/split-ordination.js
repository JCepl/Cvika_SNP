"use strict";

const splitOrdinationGeneration = $("#split-ordination-generation");
const splitOrdinationButtons = all("[data-split-ordination]");
const splitOrdinationResults = { pca: null, dapc: null };
let splitPcaRatio = null;
let splitCRecall = null;
let splitExperiment;
let splitExperimentJob;
const splitPairs = [[0, 1], [0, 2], [1, 2]];
const splitGuessStart = $("#split-guess-start");
const splitGuessPlot = $("#split-guess-plot");
const splitGuessForm = $("#split-guess-form");
const splitGuessChoice = $("#split-guess-choice");
const splitGuessNext = $("#split-guess-next");
let splitGuess;

function splitOrdinationSample(run, checkpoint) {
  const { n, populations, loci } = run.settings;
  const perPopulation = Math.min(n, 30);
  const markerCount = Math.min(loci, 800);
  const stride = run.tracedGenerations.length;
  const counts = run.counts.map(() => new Uint16Array(loci));
  const sampledRun = { settings: run.settings, counts };
  const rows = Array.from({ length: perPopulation * populations }, () => new Float64Array(markerCount));
  for (let j = 0; j < markerCount; j += 1) {
    const locus = Math.floor(j * loci / markerCount);
    for (let population = 0; population < populations; population += 1) {
      counts[population][locus] = run.trajectories[(population * loci + locus) * stride + checkpoint];
    }
    const dosages = sampleGenotypes(sampledRun, locus, perPopulation);
    rows.forEach((row, i) => { row[j] = dosages[i]; });
  }
  return { rows, perPopulation, markerCount };
}

function oneDimensionalSplitScores(points) {
  // Seeded jitter separates overlapping symbols vertically without creating a second axis.
  const random = seededRandom(702);
  return points.map(([value]) => [value, (random() - 0.5) * 0.12]);
}

function runSplitOrdination(method) {
  const checkpoint = Number(splitOrdinationGeneration.value);
  const splitOrdinationPlot = $("#split-ordination-" + method);
  const splitOrdinationStatus = $("#split-ordination-" + method + "-status");
  const generation = splitExperiment.tracedGenerations[checkpoint];
  const { populations, loci } = splitExperiment.settings;
  const { rows, perPopulation, markerCount } = splitOrdinationSample(splitExperiment, checkpoint);
  const groups = rows.map((_, i) => Math.floor(i / perPopulation));
  const names = Array.from({ length: populations }, (_, i) => "Population " + populationName(i));
  const fit = postPca(rows, method === "pca" ? 2 : 8);
  const sampleNote = "Generation " + generation + " · " + perPopulation + " individuals per population · " +
    markerCount + (markerCount < loci ? " evenly spaced SNPs sampled from " + loci : " SNPs") + ".";
  if (method === "pca") splitPcaRatio = null;
  else {
    splitCRecall = null;
    $("#split-dapc-tuning").hidden = true;
  }
  if (!fit.axes.length) {
    splitOrdinationResults[method] = null;
    splitOrdinationPlot.hidden = true;
    splitOrdinationStatus.textContent = sampleNote + " No SNP dosage varies among the sampled individuals.";
    updateSplitTask();
    return;
  }

  let points, x, y, note;
  if (method === "pca") {
    points = rows.map(fit.project);
    x = "PC1 (" + (fit.variance[0] * 100).toFixed(1) + "%)";
    y = fit.axes.length > 1 ? "PC2 (" + (fit.variance[1] * 100).toFixed(1) + "%)" : "";
    note = "The population colors are added after fitting.";
    if (populations === 3 && fit.axes.length > 1) {
      const centers = Array.from({ length: 3 }, () => [0, 0]);
      points.forEach(([a, b], i) => {
        centers[groups[i]][0] += a / perPopulation;
        centers[groups[i]][1] += b / perPopulation;
      });
      const distance = (i, j) => Math.hypot(centers[i][0] - centers[j][0], centers[i][1] - centers[j][1]);
      const near = distance(0, 1), far = Math.min(distance(0, 2), distance(1, 2));
      splitPcaRatio = near > 0 ? far / near : far > 0 ? Infinity : 0;
    }
  } else {
    const scores = perPopulation >= 3 ? tunePostDapc(rows, groups, perPopulation, populations) : [];
    const best = scores.reduce((choice, current) =>
      !choice || current.accuracy > choice.accuracy ? current : choice, null);
    const retained = Math.min(best?.count ?? 1, fit.axes.length);
    const pcScores = rows.map((row) => fit.project(row).slice(0, retained));
    const discriminant = postDiscriminant(pcScores, groups, populations);
    points = pcScores.map(discriminant.project);
    x = "LD1";
    y = points[0].length > 1 ? "LD2" : "";
    if (!points[0].length) {
      splitOrdinationResults[method] = null;
      splitOrdinationPlot.hidden = true;
      splitOrdinationStatus.textContent = sampleNote + " The sampled groups have identical fitted centers.";
      updateSplitTask();
      return;
    }
    if (best) {
      if (populations === 3) splitCRecall = best.recall[2];
      $("#split-dapc-tuning-bars").innerHTML = scores.map(({ count, accuracy }) => {
        const label = count + (count === 1 ? " PC" : " PCs");
        return '<div class="split-tuning-bar' + (count === retained ? ' selected' : '') + '">' +
          '<span>' + label + '</span><meter min="0" max="1" value="' + accuracy +
          '" aria-label="' + label + ' validation accuracy"></meter><span>' +
          (100 * accuracy).toFixed(1) + '%</span></div>';
      }).join("");
      $("#split-dapc-tuning").hidden = false;
    }
    note = best
      ? "DAPC retained " + retained + (retained === 1 ? " PC" : " PCs") +
        " and displays all sampled individuals."
      : "This sample did not support PC tuning. The displayed descriptive fit uses one PC and all sampled individuals.";
  }
  if (!y) {
    points = oneDimensionalSplitScores(points);
    y = "Jitter for visibility";
    note += " Only the horizontal axis carries an ordination score.";
  }
  splitOrdinationResults[method] = { points, labels: groups.map((i) => names[i]), names, x, y };
  splitOrdinationStatus.textContent = sampleNote + " " + note;
  splitOrdinationPlot.hidden = false;
  updateSplitTask();
  drawSplitOrdination();
}

function splitMigrationCheck(run, checkpoint) {
  const pairs = splitPairs.map(([i, j]) => {
    const observed = run.metrics[checkpoint][i][j].gst, reference = run.controlMetrics[checkpoint][i][j].gst;
    return { name: populationName(i) + "–" + populationName(j), observed, reference,
      ratio: observed !== null && reference > 0 ? observed / reference : null };
  });
  const [ab, ac, bc] = pairs.map(({ ratio }) => ratio);
  const passed = pairs.every(({ ratio }) => ratio !== null) && ab <= 0.5 && ac >= 0.6 && bc >= 0.6;
  return { pairs, passed };
}

function updateSplitTask() {
  const output = $("#split-task-reading");
  if (!splitExperiment) {
    output.textContent = "";
    $("#split-control-reading").textContent = "";
    return;
  }
  const { pairs, passed } = splitMigrationCheck(splitExperiment, Number(splitOrdinationGeneration.value));
  $("#split-control-reading").textContent = "Gₛₜ with migration / control · " + pairs.map(({ name, observed, reference, ratio }) =>
    name + " " + display(observed) + " / " + display(reference) +
    (ratio === null ? "" : " (" + (ratio * 100).toFixed(0) + "% of control)")).join(" · ") +
    (pairs.some(({ ratio }) => ratio === null) ? ". A ratio needs positive Gₛₜ in its control." : ".");
  const pcaPassed = splitPcaRatio !== null && splitPcaRatio >= 1.5;
  const dapcPassed = splitCRecall !== null && splitCRecall >= 0.8;
  const ratio = splitPcaRatio === Infinity ? "A and B centers coincide" :
    splitPcaRatio === null ? "run PCA with two varying axes" : splitPcaRatio.toFixed(2) + "× (target 1.50×)";
  const recall = splitCRecall === null ? "run DAPC" : (100 * splitCRecall).toFixed(0) + "% (target 80%)";
  const complete = passed && pcaPassed && dapcPassed;
  output.textContent = (complete ? "✓ Task completed. " : "") +
    (passed ? "✓ Migration contrast met. " : "Migration contrast pending. ") +
    (pcaPassed ? "✓ " : "") + "PCA distance ratio: " + ratio + ". " +
    (dapcPassed ? "✓ " : "") + "DAPC validation for C: " + recall + ".";
  if (complete) markPracticalTask("split");
  drawSplitMetric();
}

function drawSplitOrdination() {
  if ($("#split-ordination").hidden) return;
  for (const [method, result] of Object.entries(splitOrdinationResults)) {
    if (!result) continue;
    const { points, labels, names, x, y } = result;
    drawScatter($("#split-ordination-" + method), points, labels, names, x, y);
  }
}

function makeSplitGuess(run, checkpoint) {
  const { rows, perPopulation } = splitOrdinationSample(run, checkpoint);
  const { populations, seed } = run.settings;
  if (perPopulation < 4) return null;
  const perHoldout = Math.max(1, Math.floor(perPopulation / 5));
  const training = [], groups = [], holdout = [];
  rows.forEach((row, i) => {
    const group = Math.floor(i / perPopulation);
    if (i % perPopulation < perHoldout) holdout.push({ row, group });
    else {
      training.push(row);
      groups.push(group);
    }
  });
  const trainingPerPopulation = perPopulation - perHoldout;
  const fit = postPca(training, 8);
  if (!fit.axes.length) return null;
  const scores = tunePostDapc(training, groups, trainingPerPopulation, populations);
  const best = scores.reduce((choice, current) =>
    !choice || current.accuracy > choice.accuracy ? current : choice, null);
  const retained = Math.min(best?.count ?? 1, fit.axes.length);
  const project = (row) => fit.project(row).slice(0, retained);
  const lda = postDiscriminant(training.map(project), groups, populations);
  let points = training.map((row) => lda.project(project(row)));
  if (!points[0].length) return null;
  const oneAxis = points[0].length === 1;
  if (oneAxis) points = oneDimensionalSplitScores(points);
  const random = seededRandom(seed ^ checkpoint ^ 0x54d3);
  for (let i = holdout.length - 1; i > 0; i -= 1) {
    const j = Math.floor(random() * (i + 1));
    [holdout[i], holdout[j]] = [holdout[j], holdout[i]];
  }
  const questions = holdout.slice(0, 10).map(({ row, group }) => {
    const scores = project(row);
    const point = lda.project(scores);
    return { point: oneAxis ? [point[0], 0] : point, group, prediction: lda.classify(scores) };
  });
  const names = Array.from({ length: populations }, (_, i) => "Population " + populationName(i));
  return { points, labels: groups.map((group) => names[group]), names, questions, oneAxis,
    current: 0, correct: 0, modelCorrect: 0, answered: false };
}

function drawSplitGuess() {
  if ($("#split-ordination").hidden || !splitGuess || splitGuessPlot.hidden) return;
  const { points, labels, names, questions, current, oneAxis } = splitGuess;
  drawScatter(splitGuessPlot, points, labels, names, "LD1",
    oneAxis ? "Jitter for visibility" : "LD2", {
      unknown: questions[current].point, extent: [...points, ...questions.map(({ point }) => point)]
    });
}

function showSplitGuessQuestion() {
  const { current, questions } = splitGuess;
  $("#split-guess-status").textContent = "Unknown individual " + (current + 1) + " of " + questions.length + ".";
  $("#split-guess-feedback").textContent = "";
  splitGuess.answered = false;
  splitGuessChoice.value = "";
  splitGuessChoice.disabled = false;
  splitGuessForm.querySelector('[type="submit"]').disabled = false;
  splitGuessNext.hidden = true;
  drawSplitGuess();
}

splitGuessStart.addEventListener("click", () => {
  splitGuess = makeSplitGuess(splitExperiment, Number(splitOrdinationGeneration.value));
  if (!splitGuess) {
    $("#split-guess-status").textContent = "These samples did not produce a usable discriminant axis. Try another generation or simulation.";
    return;
  }
  splitGuessChoice.innerHTML = '<option value="">Choose a population</option>' +
    splitGuess.names.map((name, i) => '<option value="' + i + '">' + name + '</option>').join("");
  splitGuessStart.textContent = "Restart guesses";
  splitGuessPlot.hidden = splitGuessForm.hidden = false;
  showSplitGuessQuestion();
  splitGuessChoice.focus();
});

splitGuessForm.addEventListener("submit", (event) => {
  event.preventDefault();
  if (!splitGuess || splitGuess.answered || !splitGuessChoice.value) return;
  const { group, prediction } = splitGuess.questions[splitGuess.current];
  const correct = Number(splitGuessChoice.value) === group;
  splitGuess.correct += Number(correct);
  splitGuess.modelCorrect += Number(prediction === group);
  splitGuess.answered = true;
  splitGuessChoice.disabled = true;
  splitGuessForm.querySelector('[type="submit"]').disabled = true;
  const finished = splitGuess.current + 1 === splitGuess.questions.length;
  $("#split-guess-feedback").textContent = (correct ? "Correct. " : "") + "Actual: " + splitGuess.names[group] +
    ". DAPC predicted " + splitGuess.names[prediction] + "." + (finished ? " Your score: " + splitGuess.correct +
      "/" + splitGuess.questions.length + ". DAPC: " + splitGuess.modelCorrect + "/" + splitGuess.questions.length + "." : "");
  splitGuessNext.hidden = finished;
});

splitGuessNext.addEventListener("click", () => {
  splitGuess.current += 1;
  showSplitGuessQuestion();
  splitGuessChoice.focus();
});

function resetSplitGuess() {
  splitGuess = null;
  splitGuessStart.textContent = "Start guessing";
  splitGuessStart.disabled = !splitExperiment || splitExperiment.settings.n < 4;
  splitGuessForm.hidden = splitGuessPlot.hidden = true;
  $("#split-guess-feedback").textContent = "";
  $("#split-guess-status").textContent = splitGuessStart.disabled
    ? "Run your experiment to start guessing." : "";
}

function resetSplitOrdination() {
  resetSplitGuess();
  splitPcaRatio = splitCRecall = null;
  $("#split-dapc-tuning").hidden = true;
  for (const method of ["pca", "dapc"]) {
    splitOrdinationResults[method] = null;
    $("#split-ordination-" + method).hidden = true;
    $("#split-ordination-" + method + "-status").textContent = "";
  }
  updateSplitTask();
}

function setSplitCheckpoint(index) {
  const generation = splitExperiment.tracedGenerations[index];
  splitOrdinationGeneration.value = index;
  splitOrdinationGeneration.setAttribute("aria-valuetext", "Generation " + generation);
  $("#split-ordination-generation-value").value = generation;
}

splitOrdinationGeneration.addEventListener("input", () => {
  const index = Number(splitOrdinationGeneration.value);
  setSplitCheckpoint(index);
  resetSplitOrdination();
});
for (const button of splitOrdinationButtons) {
  button.addEventListener("click", () => runSplitOrdination(button.dataset.splitOrdination));
}
const splitExperimentForm = $("#split-experiment");
const splitExperimentAbort = $("#split-experiment-abort");
const splitExperimentProgress = $("#split-experiment-progress");

const splitMap = $("#split-experiment-map");
const splitMapPopulation = $("#split-map-population");
const splitMapStands = [{ x: 4, y: 10 }, { x: 16, y: 10 }, { x: 10, y: 3 }];
let splitMapDrag = null;

function drawSplitMap() {
  const peak = Number(splitExperimentForm.elements.peak.value) / 100;
  const scale = Number(splitExperimentForm.elements.scale.value);
  const routes = distanceMigration(splitMapStands, peak, Math.max(0.5, scale), 4);
  $("#split-map-rates").textContent = splitPairs.map(([i, j]) =>
    populationName(i) + "–" + populationName(j) + " · " +
    distanceBetween(splitMapStands[i], splitMapStands[j], 4).toFixed(1) + " km · " +
    formatRate(routes[i][j]) + " each way").join("  |  ");
  if ($("#split-ordination").hidden) return;
  const { context: ctx, width, height } = canvasFrame(splitMap);
  const { x, y } = mapGeometry(width, height);
  ctx.fillStyle = "#edf3e9";
  ctx.fillRect(x(0), y(landscapeHeight), x(landscapeWidth) - x(0), y(0) - y(landscapeHeight));
  ctx.strokeStyle = "#ccd9ce";
  ctx.lineWidth = 1;
  for (const east of [0, 5, 10, 15, 20]) {
    ctx.beginPath(); ctx.moveTo(x(east), y(0)); ctx.lineTo(x(east), y(landscapeHeight)); ctx.stroke();
  }
  for (const north of [0, 3.5, 7, 10.5, 14]) {
    ctx.beginPath(); ctx.moveTo(x(0), y(north)); ctx.lineTo(x(landscapeWidth), y(north)); ctx.stroke();
  }
  for (const [i, j] of splitPairs) {
    ctx.strokeStyle = "#64867a";
    ctx.lineWidth = 0.7 + 7 * routes[i][j];
    const a = splitMapStands[i], b = splitMapStands[j];
    ctx.beginPath(); ctx.moveTo(x(a.x), y(a.y)); ctx.lineTo(x(b.x), y(b.y)); ctx.stroke();
  }
  ctx.textAlign = "center";
  splitMapStands.forEach((stand, i) => {
    ctx.beginPath(); ctx.arc(x(stand.x), y(stand.y), i === Number(splitMapPopulation.value) ? 12 : 9, 0, Math.PI * 2);
    ctx.fillStyle = colors[i];
    ctx.fill();
    ctx.fillStyle = "white";
    ctx.fillText(populationName(i), x(stand.x), y(stand.y) + 4);
  });
  ctx.fillStyle = "#294740";
  ctx.fillText("80 × 56 km", (x(0) + x(landscapeWidth)) / 2, y(0) + 18);
}

function placeSplitStand(event, index) {
  const rect = splitMap.getBoundingClientRect();
  const { unit, left, bottom } = mapGeometry(rect.width, rect.height);
  splitMapStands[index] = {
    x: Math.max(0, Math.min(landscapeWidth, (event.clientX - rect.left - left) / unit)),
    y: Math.max(0, Math.min(landscapeHeight, (rect.top + bottom - event.clientY) / unit))
  };
  if (splitExperiment) $("#split-run-reading").textContent = "Map changed. Run again to update the results.";
  drawSplitMap();
}

splitMap.addEventListener("pointerdown", (event) => {
  if (splitExperimentJob) return;
  const rect = splitMap.getBoundingClientRect();
  const { x, y } = mapGeometry(rect.width, rect.height);
  const marker = splitMapStands.findIndex((stand) =>
    Math.hypot(rect.left + x(stand.x) - event.clientX, rect.top + y(stand.y) - event.clientY) < 13);
  splitMapDrag = marker < 0 ? Number(splitMapPopulation.value) : marker;
  splitMapPopulation.value = splitMapDrag;
  splitMap.setPointerCapture(event.pointerId);
  placeSplitStand(event, splitMapDrag);
});
splitMap.addEventListener("pointermove", (event) => {
  if (splitMapDrag !== null && !splitExperimentJob) placeSplitStand(event, splitMapDrag);
});
splitMap.addEventListener("lostpointercapture", () => { splitMapDrag = null; });
splitMapPopulation.addEventListener("change", drawSplitMap);
splitExperimentForm.addEventListener("input", drawSplitMap);

const splitMetricPair = $("#split-metric-pair");
const splitMetricName = $("#split-metric-name");

function drawSplitMetric() {
  if (!splitExperiment || $("#split-ordination").hidden) return;
  const [a, b] = splitPairs[Number(splitMetricPair.value)];
  const key = splitMetricName.value;
  const { tracedGenerations, metrics, controlMetrics } = splitExperiment;
  const series = [metrics, controlMetrics].map((data) => data.map((matrix) => matrix[a][b][key]));
  const values = series.flat().filter((value) => value !== null);
  const low = Math.min(0, ...values), high = Math.max(0.01, ...values);
  const { context: ctx, width, height } = canvasFrame($("#split-metric-plot"));
  const left = 43, right = width - 18, top = 17, bottom = height - 33;
  const x = (index) => left + tracedGenerations[index] / tracedGenerations.at(-1) * (right - left);
  const y = (value) => bottom - (value - low) / (high - low) * (bottom - top);
  ctx.fillStyle = "#294740";
  for (let i = 0; i <= 4; i += 1) {
    const value = low + i * (high - low) / 4;
    ctx.fillText(value.toFixed(2), 3, y(value) + 4);
    ctx.strokeStyle = "#dce5dc";
    ctx.beginPath(); ctx.moveTo(left, y(value)); ctx.lineTo(right, y(value)); ctx.stroke();
  }
  const picked = Number(splitOrdinationGeneration.value);
  ctx.strokeStyle = "#aebfb4";
  ctx.beginPath(); ctx.moveTo(x(picked), top); ctx.lineTo(x(picked), bottom); ctx.stroke();
  ctx.fillText("0", left, bottom + 18);
  ctx.fillText("Generation " + tracedGenerations.at(-1), right - 90, bottom + 18);
  series.forEach((rows, j) => {
    ctx.strokeStyle = ctx.fillStyle = colors[j];
    ctx.lineWidth = 2;
    ctx.setLineDash(linePatterns[j]);
    ctx.beginPath();
    let connected = false;
    rows.forEach((value, i) => {
      if (value === null) connected = false;
      else {
        if (connected) ctx.lineTo(x(i), y(value));
        else ctx.moveTo(x(i), y(value));
        connected = true;
      }
    });
    ctx.stroke();
    ctx.setLineDash([]);
    if (rows[picked] !== null) {
      ctx.beginPath(); ctx.arc(x(picked), y(rows[picked]), 4, 0, Math.PI * 2); ctx.fill();
    }
  });
  drawLineLegend($("#split-metric-legend"), [[0, "With migration"], [1, "Zero-migration control"]]);
  $("#split-metric-value").textContent = "Generation " + tracedGenerations[picked] +
    " · with migration " + display(series[0][picked]) + " · control " + display(series[1][picked]);
}

splitMetricPair.addEventListener("change", drawSplitMetric);
splitMetricName.addEventListener("change", drawSplitMetric);

function finishSplitExperiment(message) {
  clearTimeout(splitExperimentJob.timer);
  splitExperimentJob = null;
  for (const control of splitExperimentForm.elements) control.disabled = false;
  splitExperimentAbort.hidden = true;
  splitOrdinationGeneration.disabled = !splitExperiment;
  splitOrdinationButtons.forEach((button) => { button.disabled = !splitExperiment; });
  splitGuessStart.disabled = !splitExperiment;
  $("#split-run-reading").textContent = message;
}

splitExperimentForm.addEventListener("submit", (event) => {
  event.preventDefault();
  if (splitExperimentJob) return;
  const values = Object.fromEntries([...new FormData(splitExperimentForm)].map(([key, value]) => [key, Number(value)]));
  const { n, loci, generations, seed, peak, scale } = values;
  const matrix = distanceMigration(splitMapStands, peak / 100, scale, 4);
  const settings = { n, loci, generations, seed, populations: 3, mutation: 7e-9, matrix };
  const controlSettings = { ...settings, matrix: undefined, migration: 0 };
  const job = { simulation: simulate(settings), primary: null, timer: null };
  splitExperimentJob = job;
  for (const control of splitExperimentForm.elements) control.disabled = control !== splitExperimentAbort;
  splitExperimentAbort.hidden = splitExperimentProgress.hidden = false;
  splitExperimentProgress.value = 0;
  splitOrdinationButtons.forEach((button) => { button.disabled = true; });
  splitGuessStart.disabled = true;
  splitOrdinationGeneration.disabled = true;
  $("#split-run-reading").textContent = "Running the migration experiment…";

  function advance() {
    try {
      const deadline = performance.now() + 10;
      let step;
      do { step = job.simulation.next(); } while (!step.done && performance.now() < deadline);
      if (!step.done) {
        splitExperimentProgress.value = Math.floor((step.value + (job.primary ? 100 : 0)) / 2);
      } else if (!job.primary) {
        job.primary = step.value;
        job.simulation = simulate(controlSettings);
        splitExperimentProgress.value = 50;
        $("#split-run-reading").textContent = "Running the matched zero-migration control…";
      } else {
        const primary = { settings, ...job.primary };
        const control = { settings, ...step.value };
        splitExperiment = { ...primary,
          metrics: primary.tracedGenerations.map((_, i) => pairwiseDifferentiation(primary, i)),
          controlMetrics: control.tracedGenerations.map((_, i) => pairwiseDifferentiation(control, i)) };
        splitExperimentProgress.value = 100;
        $("#split-ordination-controls").hidden = $("#split-metric-comparison").hidden = false;
        splitOrdinationGeneration.max = splitExperiment.tracedGenerations.length - 1;
        setSplitCheckpoint(splitExperiment.tracedGenerations.length - 1);
        resetSplitOrdination();
        finishSplitExperiment("Experiment and control ready · " + n + " individuals per population · seed " + seed + ".");
        return;
      }
      job.timer = setTimeout(advance, 0);
    } catch (error) {
      console.error(error);
      splitExperimentProgress.hidden = true;
      finishSplitExperiment("The run stopped before completion.");
    }
  }
  job.timer = setTimeout(advance, 0);
});

splitExperimentAbort.addEventListener("click", () => {
  splitExperimentProgress.hidden = true;
  finishSplitExperiment("Experiment aborted.");
});
function drawSplitPage() {
  drawSplitMap();
  drawSplitMetric();
  drawSplitOrdination();
  drawSplitGuess();
}

window.addEventListener("hashchange", drawSplitPage);
window.addEventListener("resize", drawSplitPage);
drawSplitPage();
