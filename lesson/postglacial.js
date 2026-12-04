"use strict";

const postForm = $("#post-form");
const postFutureForm = $("#post-future-form");
const postButtons = all("[data-post-analysis]");
let postRun = null;
let postTimer = null;
let postDisplay = null;
let postProjection = null;

const postLayers = [
  ["elevation", "Elevation", "m"],
  ["continentality", "Continentality (eastward index)", "%"],
  ["temperature", "Growing-season mean temperature", "°C"],
  ["precipitation", "Growing-season precipitation", "mm"],
  ["bio1", "BIO1 · Annual mean temperature", "°C"],
  ["bio4", "BIO4 · Temperature seasonality", "SD × 100"],
  ["bio6", "BIO6 · Minimum temperature of coldest month", "°C"],
  ["bio7", "BIO7 · Annual temperature range", "°C"],
  ["bio12", "BIO12 · Annual precipitation", "mm"],
  ["bio15", "BIO15 · Precipitation seasonality", "% CV"]
];

function postClimateField(seed) {
  const random = seededRandom(seed ^ 92631);
  const hills = Array.from({ length: 4 }, () => ({
    x: 2 + 16 * random(), y: 1 + 12 * random(), height: 220 + 400 * random()
  }));
  const phase = random() * 2 * Math.PI;
  return (x, y) => {
    const continentality = 100 * x / 20;
    const elevation = 270 + hills.reduce((sum, hill) => sum + hill.height *
      Math.exp(-((x - hill.x) ** 2 + (y - hill.y) ** 2) / 18), 0);
    const annualMean = 10.1 - 0.23 * y - 0.006 * (elevation - 270) + 0.55 * Math.cos(x / 4 + phase);
    const annualRain = 760 - 8 * x + 0.68 * (elevation - 270) + 42 * Math.sin(y / 3 + phase);
    const months = Array.from({ length: 12 }, (_, i) => {
      const summer = -Math.cos(i * Math.PI / 6);
      return {
        temp: annualMean + (7 + 0.06 * continentality) * summer,
        rain: annualRain / 12 * (1 + (0.18 + 0.0025 * continentality) * summer)
      };
    });
    const growing = months.slice(4, 9);
    const average = (rows, key) => rows.reduce((sum, row) => sum + row[key], 0) / rows.length;
    const deviation = (key, mean) => Math.sqrt(months.reduce((sum, row) =>
      sum + (row[key] - mean) ** 2, 0) / 11);
    const coldest = Math.min(...months.map(({ temp }) => temp)) - 4;
    return {
      elevation, continentality, temperature: average(growing, "temp"), precipitation: average(growing, "rain") * growing.length,
      bio1: annualMean, bio4: 100 * deviation("temp", annualMean), bio6: coldest,
      bio7: Math.max(...months.map(({ temp }) => temp)) + 4 - coldest,
      bio12: annualRain, bio15: 100 * deviation("rain", annualRain / 12) / (annualRain / 12)
    };
  };
}

function postStands(populations, seed, climate = postClimateField(seed)) {
  const random = seededRandom(seed ^ 7215);
  return Array.from({ length: populations }, (_, i) => {
    const y = 0.6 + 12.8 * (i + random()) / populations;
    const x = 1 + 18 * random();
    return { x, y, ...climate(x, y), trees: [{ x, y }] };
  });
}

function postSettings() {
  const values = Object.fromEntries([...new FormData(postForm)].map(([key, value]) => [key, Number(value)]));
  values.sample = Math.min(values.sample, values.n);
  const { populations, selection, migration, seed, loci } = values;
  const stands = postStands(populations, seed);
  const qtls = teachingQtl(loci).map((qtl, i) => i < 3 ? qtl :
    { ...qtl, precipitation: [350, 460, 570][i - 3] });
  const landscape = { stands, selection, qtls, mode: "spatial" };
  return { ...values, landscape, matrix: distanceMigration(stands, migration, 120, 40) };
}

const postLayerSelect = $("#post-layer");
const postMapStand = $("#post-map-stand");
postLayerSelect.innerHTML = postLayers.map(([key, label]) => '<option value="' + key + '">' + label + '</option>').join("");
postLayerSelect.value = "temperature";
let postMapPreview;

function drawPostMap() {
  if ($("#postglacial").hidden) return;
  const count = postForm.elements.namedItem("populations");
  const seed = postForm.elements.namedItem("seed");
  if (!count.value || !seed.value || !count.validity.valid || !seed.validity.valid) return;
  const previewKey = count.value + "/" + seed.value;
  if (postMapPreview?.key !== previewKey) {
    const climate = postClimateField(Number(seed.value));
    const stands = postStands(Number(count.value), Number(seed.value), climate);
    const cells = Array.from({ length: 80 * 56 }, (_, i) =>
      climate((i % 80 + 0.5) / 4, (Math.floor(i / 80) + 0.5) / 4));
    const rows = stands.map((stand) => postLayers.slice(4).map(([key]) => stand[key]));
    const standardized = rows.map(standardizeUsing(rows));
    const pca = postPca(standardized, 2);
    postMapPreview = { key: previewKey, stands, cells, pca, scores: standardized.map(pca.project) };
    const selection = Number(postMapStand.value);
    postMapStand.innerHTML = stands.map((_, i) => '<option value="' + i + '">Stand ' + (i + 1) + '</option>').join("");
    postMapStand.value = Math.min(selection, stands.length - 1);
  }
  const { stands, cells, pca, scores } = postMapPreview;
  const [key, label, unit] = postLayers.find(([key]) => key === postLayerSelect.value);
  const selected = Number(postMapStand.value);
  const { context: ctx, width, height } = canvasFrame($("#post-map"));
  const { x, y } = mapGeometry(width, height);
  const values = cells.map((cell) => cell[key]);
  const low = Math.min(...values), high = Math.max(...values);
  values.forEach((value, i) => {
    const east = (i % 80) / 4, north = Math.floor(i / 80) / 4;
    const portion = (value - low) / (high - low || 1);
    ctx.fillStyle = "hsl(" + (220 - 190 * portion) + " 64% " + (73 - 14 * portion) + "%)";
    ctx.fillRect(x(east), y(north + 0.25), x(0.25) - x(0) + 0.5, y(0) - y(0.25) + 0.5);
  });
  ctx.fillStyle = "#294740";
  ctx.fillText("N ↑", x(0), y(14) - 9);
  ctx.fillText("200 km", x(15), y(0) + 19);
  ctx.fillRect(x(15), y(0) + 5, x(20) - x(15), 2);
  for (const [i, stand] of stands.entries()) {
    ctx.fillStyle = i === selected ? "#7d143e" : "#183e37";
    ctx.beginPath();
    ctx.arc(x(stand.x), y(stand.y), i === selected ? 5 : 3, 0, 2 * Math.PI);
    ctx.fill();
    if (stands.length <= 35 || i === selected) ctx.fillText(i + 1, x(stand.x) + 5, y(stand.y) + 3);
  }
  $("#post-map-key").textContent = label + " · blue " + low.toFixed(1) + " to orange " +
    high.toFixed(1) + " " + unit + " · Stand " + (selected + 1) + " = " + stands[selected][key].toFixed(1) + " " + unit;
  drawScatter($("#post-climate-pca"), scores, [], [],
    "Climate PC1 (" + (100 * pca.variance[0]).toFixed(1) + "%)",
    "Climate PC2 (" + (100 * pca.variance[1]).toFixed(1) + "%)", {
      unknown: scores[selected],
      pointLabels: stands.map((_, i) => stands.length <= 35 || i === selected ? String(i + 1) : "")
    });
}

postLayerSelect.addEventListener("change", drawPostMap);
postMapStand.addEventListener("change", drawPostMap);
$("#post-reroll").addEventListener("click", () => {
  const seed = postForm.elements.namedItem("seed");
  seed.value = (Number(seed.value) + 1) >>> 0;
  drawPostMap();
});

function finishPostRun(message) {
  clearTimeout(postTimer);
  postTimer = null;
  for (const control of postForm.elements) control.disabled = false;
  $("#post-abort").hidden = true;
  $("#post-status").textContent = message;
  for (const button of [...postButtons, $("#post-project")]) button.disabled = !postRun;
}

postForm.addEventListener("submit", (event) => {
  event.preventDefault();
  if (postTimer !== null) return;
  const settings = postSettings();
  const simulation = simulate(settings);
  const progress = $("#post-progress");
  progress.hidden = false;
  progress.value = 0;
  $("#post-status").textContent = "Evolving stands…";
  for (const control of postForm.elements) control.disabled = true;
  $("#post-abort").disabled = $("#post-abort").hidden = false;
  for (const button of [...postButtons, $("#post-project")]) button.disabled = true;
  function advance() {
    try {
      const deadline = performance.now() + 10;
      let step;
      do { step = simulation.next(); } while (!step.done && performance.now() < deadline);
      if (!step.done) {
        progress.value = step.value;
        postTimer = setTimeout(advance, 0);
        return;
      }
      postRun = { settings, ...step.value };
      postAnalysisStand.innerHTML = '<option value="">All stands</option>' +
        settings.landscape.stands.map((_, i) => '<option value="' + i + '">Stand ' + (i + 1) + '</option>').join("");
      postDisplay = postProjection = null;
      for (const id of ["#post-plot", "#post-offset-plot", "#post-offset-choice"]) $(id).hidden = true;
      for (const id of ["#post-analysis-table", "#post-offset-table", "#post-future-status", "#post-analysis-status"]) {
        $(id).textContent = "";
      }
      progress.value = 100;
      const { populations, sample, generations, years, seed } = settings;
      const final = postRun.rows.at(-1);
      finishPostRun(populations + " stands · " + populations * sample + " sampled trees · " +
        generations * years + " historical years · seed " + seed + " · final Gₛₜ " + display(final.gst) +
        " · " + postRun.mutations + " mutation events");
    } catch (error) {
      console.error(error);
      finishPostRun("The simulation stopped before completion.");
    }
  }
  postTimer = setTimeout(advance, 0);
});
$("#post-abort").addEventListener("click", () => finishPostRun("Run aborted."));

function postSample(run) {
  const { sample, populations, loci } = run.settings;
  const rows = Array.from({ length: sample * populations }, () => new Float64Array(loci));
  for (let locus = 0; locus < loci; locus += 1) {
    const dosages = sampleGenotypes(run, locus, sample);
    rows.forEach((row, i) => { row[locus] = dosages[i]; });
  }
  return rows;
}

function postPca(rows, components) {
  const width = rows[0].length;
  const means = new Float64Array(width);
  for (const row of rows) for (let j = 0; j < width; j += 1) means[j] += row[j] / rows.length;
  const centered = rows.map((row) => row.map((value, j) => value - means[j]));
  const total = centered.reduce((sum, row) => sum + sumProducts(row, row), 0);
  const axes = [], variance = [];
  const random = seededRandom(4814);
  for (let k = 0; k < Math.min(components, width); k += 1) {
    let v = Float64Array.from(means, () => random() - 0.5);
    let norm = 0;
    for (let iteration = 0; iteration < 50; iteration += 1) {
      const next = new Float64Array(width);
      for (const row of centered) {
        const score = sumProducts(row, v);
        for (let j = 0; j < width; j += 1) next[j] += row[j] * score;
      }
      for (const axis of axes) {
        const projection = sumProducts(next, axis);
        for (let j = 0; j < width; j += 1) next[j] -= projection * axis[j];
      }
      norm = Math.sqrt(sumProducts(next, next));
      if (norm < 1e-10) break;
      v = next.map((value) => value / norm);
    }
    if (norm < 1e-10) break;
    axes.push(v);
    variance.push(centered.reduce((sum, row) => sum + sumProducts(row, v) ** 2, 0) / total);
  }
  return { axes, variance, project: (row) => axes.map((axis) => {
    let score = 0;
    for (let j = 0; j < width; j += 1) score += (row[j] - means[j]) * axis[j];
    return score;
  }) };
}

function postDiscriminant(training, groups, count) {
  const dimensions = training[0].length;
  const sizes = new Uint16Array(count);
  const means = Array.from({ length: count }, () => new Float64Array(dimensions));
  training.forEach((row, i) => {
    sizes[groups[i]] += 1;
    row.forEach((value, j) => { means[groups[i]][j] += value; });
  });
  means.forEach((row, i) => { for (let j = 0; j < dimensions; j += 1) row[j] /= sizes[i]; });
  const covariance = means[0].map((_, j) => training.reduce((sum, row, i) =>
    sum + (row[j] - means[groups[i]][j]) ** 2, 0) / (training.length - count));
  const ridge = Math.max(1e-10, covariance.reduce((a, b) => a + b, 0) / dimensions * 1e-7);
  const lower = Array.from({ length: dimensions }, () => new Float64Array(dimensions));
  for (let i = 0; i < dimensions; i += 1) {
    for (let j = 0; j <= i; j += 1) {
      let value = training.reduce((sum, row, k) =>
        sum + (row[i] - means[groups[k]][i]) * (row[j] - means[groups[k]][j]), 0) /
        (training.length - count);
      for (let k = 0; k < j; k += 1) value -= lower[i][k] * lower[j][k];
      lower[i][j] = i === j ? Math.sqrt(value + ridge) : value / lower[j][j];
    }
  }
  function whiten(row) {
    const transformed = new Float64Array(dimensions);
    for (let i = 0; i < dimensions; i += 1) {
      transformed[i] = (row[i] - sumProducts(lower[i], transformed)) / lower[i][i];
    }
    return transformed;
  }
  const centers = means.map(whiten);
  const ld = postPca(centers, 2);
  return {
    project: (row) => ld.project(whiten(row)),
    classify: (row) => {
      const transformed = whiten(row);
      const distances = centers.map((center) => center.reduce((sum, value, j) => sum + (value - transformed[j]) ** 2, 0));
      return distances.indexOf(Math.min(...distances));
    }
  };
}

function postRda(run, markerList) {
  const { n, landscape, loci } = run.settings;
  const climate = landscape.stands.map(({ temperature, precipitation }) => [temperature, precipitation]);
  const means = [0, 1].map((j) => climate.reduce((sum, row) => sum + row[j], 0) / climate.length);
  const scales = means.map((mean, j) => Math.sqrt(climate.reduce((sum, row) => sum + (row[j] - mean) ** 2, 0) /
    (climate.length - 1)));
  const x = climate.map((row) => row.map((value, j) => (value - means[j]) / scales[j]));
  const a = x.map((row) => row[0]), b = x.map((row) => row[1]);
  const aa = sumProducts(a, a), ab = sumProducts(a, b), bb = sumProducts(b, b);
  const determinant = aa * bb - ab * ab;
  const coefficients = [];
  let total = 0, explained = 0;
  const included = markerList || Array.from({ length: loci }, (_, i) => i);
  const fitted = climate.map(() => new Float64Array(included.length));
  for (const [j, locus] of included.entries()) {
    const response = run.counts.map((row) => row[locus] / (2 * n));
    const mean = response.reduce((sum, value) => sum + value, 0) / response.length;
    const centered = response.map((value) => value - mean);
    const ay = sumProducts(a, centered), by = sumProducts(b, centered);
    const beta = [(bb * ay - ab * by) / determinant, (aa * by - ab * ay) / determinant];
    coefficients.push(beta);
    x.forEach((row, i) => { fitted[i][j] = sumProducts(row, beta); });
    explained += beta[0] * ay + beta[1] * by;
    total += sumProducts(centered, centered);
  }
  return { climate, scales, coefficients, fitted, r2: total ? explained / total : 0 };
}

const postBands = ["Cool origin", "Intermediate origin", "Warm origin"];
function postBand(stand) {
  return postBands[stand.temperature < 11.3 ? 0 : stand.temperature < 14.7 ? 1 : 2];
}

function tunePostDapc(rows, groups, sample, populations) {
  const candidates = [1, 2, 4, 8];
  const correct = candidates.map(() => 0);
  const correctByGroup = candidates.map(() => Array(populations).fill(0));
  for (let fold = 0; fold < 3; fold += 1) {
    const train = [], trainGroups = [], validation = [], validationGroups = [];
    rows.forEach((row, i) => {
      if ((i % sample) % 3 === fold) {
        validation.push(row);
        validationGroups.push(groups[i]);
      } else {
        train.push(row);
        trainGroups.push(groups[i]);
      }
    });
    const fit = postPca(train, candidates.at(-1));
    const trainingScores = train.map(fit.project);
    const validationScores = validation.map(fit.project);
    candidates.forEach((count, j) => {
      if (count > fit.axes.length || correct[j] === null) {
        correct[j] = null;
        return;
      }
      const lda = postDiscriminant(trainingScores.map((row) => row.slice(0, count)), trainGroups, populations);
      validationScores.forEach((row, i) => {
        if (lda.classify(row.slice(0, count)) === validationGroups[i]) {
          correct[j] += 1;
          correctByGroup[j][validationGroups[i]] += 1;
        }
      });
    });
  }
  const scores = candidates.flatMap((count, i) =>
    correct[i] === null ? [] : [{ count, accuracy: correct[i] / rows.length, recall: correctByGroup[i].map((n) => n / sample) }]);
  return scores;
}

const postAnalysisStand = $("#post-analysis-stand");
postAnalysisStand.addEventListener("change", drawPostAnalysis);

function runPostAnalysis(method) {
  const run = postRun;
  const { sample, populations, landscape } = run.settings;
  $("#post-analysis-table").textContent = "";
  $("#post-point-reading").textContent = "";
  if (method === "climate") {
    const predictor = $("#post-climate-predictor").value;
    const markers = scanClimateSnps(run, predictor);
    const qtls = new Set(run.qtls.map(({ locus }) => locus));
    const cutoff = 0.05 / Math.max(1, markers.length);
    const hitCount = markers.filter(({ p }) => p < cutoff).length;
    postDisplay = { markers, cutoff, qtls };
    $("#post-analysis-status").textContent = populations + " stands · " + markers.length + " markers tested against " +
      predictor + " · " + hitCount + " below the Bonferroni threshold. Orange points mark simulated QTL.";
    const unit = predictor === "temperature" ? "percentage points per °C" : "percentage points per mm";
    $("#post-analysis-table").innerHTML = associationCards(markers, unit, qtls, cutoff);
  } else if (method === "rda") {
    const qtlOnly = $("#post-rda-markers").value === "qtl";
    const markers = qtlOnly ? run.qtls.map(({ locus }) => locus) : undefined;
    const result = postRda(run, markers);
    const axes = postPca(result.fitted, 2);
    const points = result.fitted.map(axes.project);
    const radius = Math.max(0.1, ...points.map((point) => Math.hypot(...point))) * 0.75;
    const climate = ["Temperature", "Precipitation"];
    const correlation = (a, b) => {
      const pairs = a.map((value, i) => [value, b[i]]);
      const centered = pairs.map(standardizeUsing(pairs));
      return centered.reduce((sum, row) => sum + row[0] * row[1], 0) / (pairs.length - 1);
    };
    const vectors = climate.map((label, j) => ({ label, point: [0, 1].map((k) =>
      radius * correlation(result.climate.map((row) => row[j]), points.map((row) => row[k] || 0))) }));
    postDisplay = { points, labels: landscape.stands.map(postBand),
      groups: landscape.stands.map((_, i) => i), standPoints: true, vectors, x: "RDA1", y: "RDA2" };
    $("#post-analysis-status").textContent = "Temperature and precipitation fitted across " + populations +
      " stands explain " + (100 * result.r2).toFixed(2) + "% of variation in " + result.coefficients.length +
      (qtlOnly ? " known simulated QTL." : " SNPs.") +
      " Arrows show how the climate variables correlate with the fitted axes.";
    const strongest = result.coefficients.map((_, j) => ({
      locus: markers?.[j] ?? j, loadings: [0, 1].map((k) => axes.axes[k]?.[j] ?? 0)
    })).sort((a, b) => Math.hypot(...b.loadings) - Math.hypot(...a.loadings)).slice(0, 8);
    $("#post-analysis-table").innerHTML = '<h4>Largest SNP loadings</h4><div class="qtl-cards">' +
      strongest.map(({ locus, loadings }) => '<div class="qtl-card"><strong>SNP ' + (locus + 1) +
        '</strong>' + loadings.map((value, i) => '<small>RDA' + (i + 1) + ' · ' + value.toFixed(3) +
          '</small><meter class="association-meter" min="0" max="1" value="' + Math.abs(value) +
          '" aria-label="Absolute RDA' + (i + 1) + ' loading"></meter>').join("") + '</div>').join("") + '</div>';
  } else {
    const rows = postSample(run);
    const groups = rows.map((_, i) => Math.floor(i / sample));
    const labels = groups.map((group) => postBand(landscape.stands[group]));
    if (method === "pca") {
      const fit = postPca(rows, 2);
      postDisplay = { points: rows.map(fit.project), labels, groups,
        x: "PC1 (" + ((fit.variance[0] || 0) * 100).toFixed(1) + "%)",
        y: "PC2 (" + ((fit.variance[1] || 0) * 100).toFixed(1) + "%)" };
      $("#post-analysis-status").textContent = "PCA on centered diploid SNP dosages · " + rows.length +
        " trees. Origin climate is added as color after fitting.";
    } else {
      const scores = tunePostDapc(rows, groups, sample, populations);
      if (!scores.length) {
        postDisplay = null;
        $("#post-plot").hidden = true;
        $("#post-analysis-status").textContent = "DAPC needs variable SNPs in each training fold.";
        return;
      }
      const best = scores.reduce((choice, current) => current.accuracy > choice.accuracy ? current : choice);
      const pca = postPca(rows, best.count);
      const fittedScores = rows.map(pca.project);
      const lda = postDiscriminant(fittedScores, groups, populations);
      postDisplay = { points: fittedScores.map(lda.project), labels, groups, x: "LD1", y: "LD2" };
      $("#post-analysis-status").textContent = "Selected " + best.count + " PCs by three-fold cross-validation. " +
        "The final fit uses all " + rows.length + " sampled trees from " + populations + " stands. " +
        "Cross-validation temporarily sets some trees aside to tune the model. The plot describes the full sample.";
      $("#post-analysis-table").innerHTML = '<div class="qtl-cards">' + scores.map(({ count, accuracy }) =>
        '<div class="qtl-card"><strong>' + count + (count === 1 ? ' PC' : ' PCs') +
        (count === best.count ? ' · selected' : '') + '</strong><meter class="association-meter" min="0" max="1" value="' +
        accuracy + '" aria-label="Cross-validation accuracy"></meter><small>' + (accuracy * 100).toFixed(1) +
        '% validation accuracy</small></div>').join("") + '</div>';
    }
  }
  $("#post-plot").hidden = false;
  postAnalysisStand.disabled = !postDisplay.groups;
  drawPostAnalysis();
}

let postPointsOnCanvas = [];

function drawPostAnalysis() {
  if ($("#postglacial").hidden || !postDisplay) return;
  const canvas = $("#post-plot");
  if (postDisplay.points) {
    const points = postDisplay.points.map((row) => [row[0] || 0, row[1] || 0]);
    const selected = postAnalysisStand.value;
    const { x, y } = drawScatter(canvas, points, postDisplay.labels, postBands, postDisplay.x, postDisplay.y, {
      highlighted: selected === "" ? undefined : postDisplay.groups.map((group) => group === Number(selected)),
      pointLabels: postDisplay.standPoints ? postDisplay.groups.map((group) =>
        selected === "" || group === Number(selected) ? String(group + 1) : "") : undefined,
      vectors: postDisplay.vectors, extent: [...points, ...(postDisplay.vectors || []).map(({ point }) => point)]
    });
    postPointsOnCanvas = points.map(([a, b]) => [x(a), y(b)]);
    return;
  }
  postPointsOnCanvas = [];
  const { markers, cutoff, qtls } = postDisplay;
  const { context: ctx, width, height } = canvasFrame(canvas);
  const log = (p) => -Math.log10(Math.max(1e-300, p));
  const maximum = Math.max(3, log(cutoff), ...markers.map(({ p }) => log(p)));
  const x = (locus) => 38 + (width - 56) * (locus + 0.5) / postRun.settings.loci;
  const y = (score) => height - 31 - (height - 55) * score / maximum;
  ctx.fillStyle = "#294740";
  ctx.fillText("−log₁₀(p)", 38, 15);
  for (let i = 0; i <= 4; i += 1) {
    const score = maximum * i / 4;
    ctx.fillText(score.toFixed(1), 3, y(score) + 4);
    ctx.strokeStyle = "#dce5dc";
    ctx.beginPath(); ctx.moveTo(38, y(score)); ctx.lineTo(width - 18, y(score)); ctx.stroke();
  }
  ctx.strokeStyle = "#a94934";
  ctx.setLineDash([6, 3]);
  ctx.beginPath(); ctx.moveTo(38, y(log(cutoff))); ctx.lineTo(width - 18, y(log(cutoff))); ctx.stroke();
  ctx.setLineDash([]);
  for (const { p, locus } of markers) {
    ctx.fillStyle = qtls.has(locus) ? "#a94934" : "#146956";
    ctx.beginPath(); ctx.arc(x(locus), y(log(p)), qtls.has(locus) ? 4 : 2.2, 0, 2 * Math.PI); ctx.fill();
  }
  ctx.fillStyle = "#294740";
  ctx.fillText("SNP index · orange points are the simulated QTL", 38, height - 9);
}

for (const button of postButtons) {
  button.addEventListener("click", () => runPostAnalysis(button.dataset.postAnalysis));
}

function projectPostClimate(run, scenario) {
  const { climate, scales, coefficients } = postRda(run);
  const selected = scenario.markers === "qtl"
    ? run.qtls.map(({ locus }) => coefficients[locus])
    : coefficients;
  return climate.map(([temperature, precipitation], i) => {
    const stand = run.settings.landscape.stands[i];
    const warming = scenario.warm + scenario.north * stand.y / landscapeHeight;
    const future = [temperature + warming, precipitation - scenario.dry];
    const change = [warming / scales[0], -scenario.dry / scales[1]];
    const outside = future.some((value, j) => value < Math.min(...climate.map((row) => row[j])) ||
      value > Math.max(...climate.map((row) => row[j])));
    return { current: [temperature, precipitation], future, outside,
      climate: Math.hypot(...change),
      genomic: Math.sqrt(selected.reduce((sum, beta) => sum + sumProducts(beta, change) ** 2, 0) /
        selected.length) };
  });
}

postFutureForm.addEventListener("submit", (event) => {
  event.preventDefault();
  if (!postRun) return;
  const values = new FormData(postFutureForm);
  const scenario = { markers: values.get("markers") };
  for (const name of ["years", "warm", "north", "dry"]) scenario[name] = Number(values.get(name));
  const rows = projectPostClimate(postRun, scenario);
  postProjection = { rows, scenario };
  const outside = rows.filter((row) => row.outside).length;
  $("#post-future-status").textContent = "Year +" + scenario.years + " · " + outside + "/" + rows.length +
    " stands leave the present temperature or precipitation range. Genomic offset uses " +
    (scenario.markers === "qtl" ? "the known simulated QTL." : "all SNPs.");
  $("#post-offset-stand").innerHTML = rows.map((_, i) => '<option value="' + i + '">Stand ' + (i + 1) + '</option>').join("");
  $("#post-offset-plot").hidden = $("#post-offset-choice").hidden = false;
  $("#post-offset-table").innerHTML = "<table><caption>Stand offsets at year +" + scenario.years +
    "</caption><thead><tr><th>Stand</th><th>Temperature (°C)</th><th>Precipitation (mm)</th><th>Climate offset</th>" +
    "<th>Genomic offset (allele frequency)</th><th>Outside present range</th></tr></thead><tbody>" +
    rows.map(({ current, future, climate, genomic, outside }, i) => "<tr><td>" + (i + 1) +
      "</td><td>" + current[0].toFixed(1) + " → " + future[0].toFixed(1) + "</td><td>" + current[1].toFixed(0) +
      " → " + future[1].toFixed(0) + "</td><td>" + climate.toFixed(2) + "</td><td>" + genomic.toFixed(4) +
      "</td><td>" + (outside ? "Yes" : "No") + "</td></tr>").join("") + "</tbody></table>";
  drawPostOffset();
});

function drawPostOffset() {
  if ($("#postglacial").hidden || !postProjection) return;
  const { rows, scenario } = postProjection;
  const selected = rows[Number($("#post-offset-stand").value)];
  const { context: ctx, width, height } = canvasFrame($("#post-offset-plot"));
  const left = 51, right = width - 18;
  for (const [i, key] of ["climate", "genomic"].entries()) {
    const top = i * height / 2 + 28, bottom = (i + 1) * height / 2 - 22;
    const maximum = Math.max(0.0001, ...rows.map((row) => row[key]));
    ctx.fillStyle = "#294740";
    ctx.fillText(key === "climate" ? "Climate offset · standardized units" :
      "Genomic offset · RMS allele-frequency change", left, top - 11);
    for (let tick = 0; tick <= 2; tick += 1) {
      const y = bottom - tick * (bottom - top) / 2;
      ctx.fillText((tick * maximum / 2).toPrecision(2), 3, y + 4);
      ctx.strokeStyle = "#dce5dc";
      ctx.beginPath(); ctx.moveTo(left, y); ctx.lineTo(right, y); ctx.stroke();
    }
    ctx.lineWidth = 2;
    ctx.strokeStyle = colors[i];
    ctx.beginPath(); ctx.moveTo(left, bottom);
    ctx.lineTo(right, bottom - (bottom - top) * selected[key] / maximum);
    ctx.stroke();
    ctx.fillText("Now", left, bottom + 15);
    ctx.fillText("+" + scenario.years + " years", Math.max(left, right - 62), bottom + 15);
  }
}

$("#post-offset-stand").addEventListener("change", drawPostOffset);
postForm.addEventListener("input", drawPostMap);
window.addEventListener("hashchange", () => { drawPostMap(); drawPostAnalysis(); drawPostOffset(); });
window.addEventListener("resize", () => { drawPostMap(); drawPostAnalysis(); drawPostOffset(); });
drawPostMap();

$("#post-plot").addEventListener("pointermove", (event) => {
  const plot = $("#post-plot");
  if (!postDisplay?.groups || !postPointsOnCanvas.length) return;
  const rect = plot.getBoundingClientRect();
  const x = event.clientX - rect.left, y = event.clientY - rect.top;
  let nearest = -1, distance = 9;
  for (const [i, [a, b]] of postPointsOnCanvas.entries()) {
    const next = Math.hypot(a - x, b - y);
    if (next < distance) { nearest = i; distance = next; }
  }
  $("#post-point-reading").textContent = nearest < 0 ? "" : "Stand " + (postDisplay.groups[nearest] + 1) +
    (postDisplay.standPoints ? "" : " · sampled tree " + (nearest % postRun.settings.sample + 1));
});
$("#post-plot").addEventListener("pointerleave", () => { $("#post-point-reading").textContent = ""; });
