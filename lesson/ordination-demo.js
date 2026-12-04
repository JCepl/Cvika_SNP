"use strict";

const turn = $("#pca-turn");
const tilt = $("#pca-tilt");
const rollControl = $("#pca-roll");
const cloudCanvas = $("#pca-3d");
const irisCanvas = $("#iris-pca");
const irisLdaCanvas = $("#iris-lda");
let irisAxes = [0, 1];
const irisColorMode = $("#iris-color-mode");
const irisK = $("#iris-k");
const irisStartBatch = $("#iris-start-batch");
const irisGuessButtons = all("[data-iris-guess]");
let irisBatchIndex = -1;
let irisGuesses = [];

const rounds = [
  { title: "Teapot", shape: teapot, stretch: [1, 0.88, 0.84], pose: [34, -26, 13] },
  { title: "Chainsaw", shape: chainsaw, stretch: [1.05, 0.96, 1.18], pose: [-49, 37, -20] },
  { title: "Forestry helmet", shape: helmet, stretch: [1.05, 0.92, 0.85], pose: [58, 24, 35] },
  { title: "Timber caliper", shape: caliper, stretch: [1, 0.98, 1.55], pose: [-64, -48, 29] },
  { title: "Forestry tractor", shape: tractor, stretch: [0.93, 1.15, 1.05], pose: [127, 46, -31] },
  { title: "Log tongs", shape: logTongs, stretch: [1.04, 1.15, 1.25], pose: [-36, 57, -42] }
];
const objectColors = ["#18705b", "#a75b19", "#18586d", "#334843"];
const checkPca = $("#check-pca");
const passingPcaScore = 80;
const alignmentResult = $("#alignment-result");
const practiceReading = $("#practice-reading");
const startPcaChallenges = $("#start-pca-challenges");
const pcaNextChapter = $("#pca-next-chapter");
let roundIndex = 0;
let pcaRound;
let roundPassed = false;

function teapot() {
  const mesh = [];
  // Sample rings around the body, lid, spout, and handle.
  function ring(count, point, part) {
    for (let i = 0; i < count; i += 1) {
      const angle = 2 * Math.PI * i / count;
      mesh.push({ xyz: point(Math.cos(angle), Math.sin(angle)), part });
    }
  }
  for (let i = 0; i <= 20; i += 1) {
    const y = -0.93 + 1.55 * i / 20;
    const radius = 1.05 * Math.sqrt(1 - ((y + 0.13) / 0.97) ** 2);
    ring(34, (c, s) => [radius * c, y, radius * s], 0);
  }
  for (let i = 0; i <= 7; i += 1) {
    const t = i / 7;
    const radius = 0.65 * (1 - 0.79 * t);
    ring(29, (c, s) => [radius * c, 0.62 + 0.20 * Math.sin(t * Math.PI / 2), radius * s], 1);
    const knobY = -0.13 + 0.26 * t;
    const knobRadius = Math.sqrt(Math.max(0, 0.14 ** 2 - knobY ** 2));
    ring(13, (c, s) => [knobRadius * c, 0.93 + knobY, knobRadius * s], 1);
  }
  for (let i = 0; i <= 15; i += 1) {
    const t = i / 15;
    const radius = 0.27 - 0.16 * t;
    ring(16, (c, s) => [0.80 + 1.25 * t, -0.14 + 0.77 * t ** 1.55 + radius * c, radius * s], 2);
  }
  for (let i = 0; i <= 17; i += 1) {
    const arc = Math.PI * i / 17;
    ring(12, (c, s) => [-0.86 - (0.67 + 0.10 * c) * Math.sin(arc),
      (0.53 + 0.10 * c) * Math.cos(arc), 0.10 * s], 3);
  }
  return mesh;
}

function addBox(mesh, center, size, part) {
  for (let normal = 0; normal < 3; normal += 1) {
    const u = (normal + 1) % 3, v = (normal + 2) % 3;
    const cols = Math.max(2, Math.ceil(size[u] / 0.13));
    const rows = Math.max(2, Math.ceil(size[v] / 0.13));
    for (const sign of [-1, 1]) {
      for (let i = 0; i <= cols; i += 1) {
        for (let j = 0; j <= rows; j += 1) {
          const xyz = [...center];
          xyz[normal] += sign * size[normal] / 2;
          xyz[u] += (i / cols - 0.5) * size[u];
          xyz[v] += (j / rows - 0.5) * size[v];
          mesh.push({ xyz, part });
        }
      }
    }
  }
}

function addTube(mesh, start, end, radius, part) {
  const delta = end.map((value, i) => value - start[i]);
  const length = Math.hypot(...delta);
  const axis = delta.map((value) => value / length);
  const side = Math.abs(axis[0]) < 0.8 ? [0, -axis[2], axis[1]] : [-axis[2], 0, axis[0]];
  const sideLength = Math.hypot(...side);
  const u = side.map((value) => value / sideLength);
  const v = [axis[1] * u[2] - axis[2] * u[1], axis[2] * u[0] - axis[0] * u[2],
    axis[0] * u[1] - axis[1] * u[0]];
  const rings = Math.max(2, Math.ceil(length / 0.09));
  const around = Math.max(12, Math.ceil(2 * Math.PI * radius / 0.10));
  for (let i = 0; i <= rings; i += 1) {
    for (let j = 0; j < around; j += 1) {
      const angle = 2 * Math.PI * j / around;
      const xyz = start.map((value, k) => value + delta[k] * i / rings +
        radius * (u[k] * Math.cos(angle) + v[k] * Math.sin(angle)));
      mesh.push({ xyz, part });
    }
  }
}

function chainsaw() {
  const mesh = [];
  addBox(mesh, [-0.62, 0, 0], [1.16, 0.76, 0.65], 1);
  addBox(mesh, [-0.44, 0.40, 0], [0.34, 0.13, 0.43], 3);
  // Narrow guide bar with rounded nose.
  addBox(mesh, [0.90, -0.10, 0], [1.90, 0.32, 0.10], 2);
  addTube(mesh, [1.85, -0.10, -0.05], [1.85, -0.10, 0.05], 0.16, 2);
  for (const y of [-0.27, 0.07]) {
    addTube(mesh, [-0.10, y, 0], [1.85, y, 0], 0.022, 3);
  }
  const rear = [[-1.10, -0.22, 0], [-1.76, -0.16, 0], [-1.81, 0.32, 0], [-1.04, 0.41, 0]];
  const front = [[-0.18, -0.13, -0.38], [-0.21, 0.64, -0.38],
    [-0.21, 0.64, 0.38], [-0.18, -0.13, 0.38]];
  for (const handle of [rear, front]) {
    for (let i = 1; i < handle.length; i += 1) addTube(mesh, handle[i - 1], handle[i], 0.07, 3);
  }
  return mesh;
}

function helmet() {
  const mesh = [];
  for (let i = 0; i <= 14; i += 1) {
    const meridian = i * Math.PI / 30;
    for (let j = 0; j < 42; j += 1) {
      const angle = j * 2 * Math.PI / 42;
      mesh.push({ xyz: [0.95 * Math.cos(meridian) * Math.cos(angle),
        0.04 + 0.81 * Math.sin(meridian), 0.77 * Math.cos(meridian) * Math.sin(angle)], part: 1 });
    }
  }
  for (let band = 0; band <= 4; band += 1) {
    for (let j = 0; j < 56; j += 1) {
      const angle = j * 2 * Math.PI / 56;
      const rim = 1 + band * 0.05;
      const visor = 0.18 * Math.max(0, Math.cos(angle)) ** 4;
      mesh.push({ xyz: [(0.92 * rim + visor) * Math.cos(angle), 0.025 - band * 0.012,
        0.74 * rim * Math.sin(angle)], part: 1 });
    }
  }
  for (const side of [-1, 1]) {
    addTube(mesh, [-0.22, 0.14, 0.69 * side], [-0.30, -0.33, 0.81 * side], 0.048, 3);
    addTube(mesh, [-0.30, -0.32, 0.74 * side], [-0.30, -0.32, 0.95 * side], 0.24, 3);
  }
  return mesh;
}

function caliper() {
  const mesh = [];
  addBox(mesh, [0, 0.38, 0], [2.78, 0.23, 0.13], 2);
  for (const x of [-1.10, 0.61]) {
    addBox(mesh, [x, -0.15, 0], [0.17, 1.16, 0.14], 2);
    addBox(mesh, [x + (x < 0 ? 0.10 : -0.10), -0.65, 0], [0.34, 0.15, 0.14], 1);
  }
  addBox(mesh, [0.61, 0.38, 0], [0.38, 0.30, 0.24], 1);
  for (let i = 0; i < 17; i += 1) {
    const x = -1.29 + i * 0.159;
    addTube(mesh, [x, 0.48, 0.068], [x, i % 4 === 0 ? 0.40 : 0.44, 0.068], 0.012, 3);
  }
  return mesh;
}

function tractor() {
  const mesh = [];
  addBox(mesh, [0, -0.23, 0], [2.49, 0.32, 0.66], 0);
  addBox(mesh, [0.68, 0.12, 0], [1.14, 0.49, 0.69], 0);
  addBox(mesh, [-0.68, 0.24, 0], [0.78, 0.42, 0.72], 0);
  addBox(mesh, [-0.68, 1.03, 0], [0.90, 0.13, 0.80], 1);
  for (const side of [-1, 1]) {
    const z = side * 0.37;
    for (const x of [-1.04, -0.31]) {
      addTube(mesh, [x, 0.43, z], [x - 0.03, 0.99, z], 0.06, 3);
    }
    for (const [x, y, radius] of [[-0.77, -0.36, 0.53], [0.82, -0.54, 0.34]]) {
      addTube(mesh, [x, y, 0.36 * side], [x, y, 0.72 * side], radius, 3);
      addTube(mesh, [x, y, 0.70 * side], [x, y, 0.75 * side], radius * 0.53, 1);
    }
  }
  addTube(mesh, [0.43, 0.33, -0.23], [0.43, 0.82, -0.23], 0.055, 3);
  return mesh;
}

function logTongs() {
  const mesh = [];
  addTube(mesh, [0, 0.51, -0.19], [0, 0.51, 0.19], 0.15, 3);
  addTube(mesh, [0, 0.58, 0], [0, 0.94, 0], 0.09, 3);
  for (let i = 0; i < 16; i += 1) {
    const start = i * Math.PI / 8;
    const end = start + Math.PI / 8;
    addTube(mesh, [0.24 * Math.cos(start), 1.10 + 0.20 * Math.sin(start), 0],
      [0.24 * Math.cos(end), 1.10 + 0.20 * Math.sin(end), 0], 0.045, 3);
  }
  for (const sign of [-1, 1]) {
    const jaw = [[0, 0.51], [0.29, 0.26], [0.65, -0.05], [0.80, -0.40],
      [0.71, -0.68], [0.47, -0.79], [0.31, -0.67]];
    for (let i = 1; i < jaw.length; i += 1) {
      addTube(mesh, [jaw[i - 1][0] * sign, jaw[i - 1][1], sign * 0.08],
        [jaw[i][0] * sign, jaw[i][1], sign * 0.08], i < 5 ? 0.095 : 0.052, i < 5 ? 1 : 3);
    }
  }
  return mesh;
}

function rotateView([x, y, z], yaw, pitch, roll = 0) {
  const rolledX = Math.cos(roll) * x - Math.sin(roll) * y;
  const rolledY = Math.sin(roll) * x + Math.cos(roll) * y;
  const horizontal = Math.cos(yaw) * rolledX + Math.sin(yaw) * z;
  const depth = -Math.sin(yaw) * rolledX + Math.cos(yaw) * z;
  return [horizontal, Math.cos(pitch) * rolledY - Math.sin(pitch) * depth,
    Math.sin(pitch) * rolledY + Math.cos(pitch) * depth];
}

function covarianceAxes(points) {
  const covariance = Array.from({ length: 3 }, (_, i) =>
    Array.from({ length: 3 }, (_, j) =>
      points.reduce((sum, { xyz }) => sum + xyz[i] * xyz[j], 0) / points.length));
  const vectors = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  // Jacobi rotations diagonalize the symmetric 3 × 3 covariance matrix.
  for (let iteration = 0; iteration < 24; iteration += 1) {
    const pairs = [[0, 1], [0, 2], [1, 2]];
    const [p, q] = pairs.reduce((best, pair) =>
      Math.abs(covariance[pair[0]][pair[1]]) > Math.abs(covariance[best[0]][best[1]]) ? pair : best);
    const cross = covariance[p][q];
    if (Math.abs(cross) < 1e-12) break;
    const pp = covariance[p][p], qq = covariance[q][q];
    const angle = 0.5 * Math.atan2(2 * cross, qq - pp);
    const c = Math.cos(angle), s = Math.sin(angle);
    for (let k = 0; k < 3; k += 1) {
      if (k !== p && k !== q) {
        const kp = covariance[k][p], kq = covariance[k][q];
        covariance[k][p] = covariance[p][k] = c * kp - s * kq;
        covariance[k][q] = covariance[q][k] = s * kp + c * kq;
      }
      const vp = vectors[k][p], vq = vectors[k][q];
      vectors[k][p] = c * vp - s * vq;
      vectors[k][q] = s * vp + c * vq;
    }
    covariance[p][p] = c * c * pp - 2 * s * c * cross + s * s * qq;
    covariance[q][q] = s * s * pp + 2 * s * c * cross + c * c * qq;
    covariance[p][q] = covariance[q][p] = 0;
  }
  return [0, 1, 2].map((i) => ({ variance: covariance[i][i], axis: vectors.map((row) => row[i]) }))
    .sort((a, b) => b.variance - a.variance);
}

function canvasFrame(element) {
  const width = element.clientWidth;
  const height = element.clientHeight;
  const scale = window.devicePixelRatio || 1;
  element.width = width * scale;
  element.height = height * scale;
  const context = element.getContext("2d");
  context.scale(scale, scale);
  context.font = "12px system-ui";
  return { context, width, height };
}

function newPcaRound() {
  const { title, shape, stretch, pose } = rounds[roundIndex];
  const [yaw, pitch, roll] = pose.map((angle) => angle * Math.PI / 180);
  const points = shape().map(({ xyz, part }) => {
    return { xyz: rotateView(xyz.map((value, i) => value * stretch[i]), yaw, pitch, roll), part };
  });
  const mean = [0, 1, 2].map((i) => points.reduce((sum, point) => sum + point.xyz[i], 0) / points.length);
  for (const point of points) point.xyz = point.xyz.map((value, i) => value - mean[i]);
  const axes = covarianceAxes(points);
  const total = axes.reduce((sum, axis) => sum + axis.variance, 0);
  pcaRound = {
    points, axes, total,
    radius: Math.max(...points.map(({ xyz }) => Math.hypot(...xyz)))
  };
  turn.value = tilt.value = rollControl.value = 0;
  turn.disabled = tilt.disabled = rollControl.disabled = roundPassed = false;
  clearAlignmentResult();
  startPcaChallenges.hidden = true;
  pcaNextChapter.hidden = true;
  checkPca.textContent = "Check alignment";
  cloudCanvas.setAttribute("aria-label", "Rotatable three-dimensional point cloud of a " + title.toLowerCase());
  $("#pca-round").textContent = roundIndex === 0 ? "Practice · " + title
    : "Challenge " + roundIndex + " of " + (rounds.length - 1) + " · " + title;
  $("#pca-round-progress").value = Math.max(0, roundIndex - 1);
  drawCloud();
}

function drawCloud() {
  if ($("#ordinate").hidden) return;
  const yaw = Number(turn.value) * Math.PI / 180;
  const pitch = Number(tilt.value) * Math.PI / 180;
  const roll = Number(rollControl.value) * Math.PI / 180;
  practiceReading.hidden = roundIndex !== 0 || !alignmentResult.hidden;
  if (!practiceReading.hidden) {
    $("#practice-live-score").textContent = alignmentScore(yaw, pitch, roll) + " / 100";
    $("#practice-live-variance").textContent = retainedVariance(yaw, pitch, roll);
  }
  const rotate = (xyz) => rotateView(xyz, yaw, pitch, roll);
  const points = pcaRound.points.map(({ xyz, part }) => ({ xyz: rotate(xyz), part }));
  const { context: ctx, width, height } = canvasFrame(cloudCanvas);
  const unit = Math.min(width, height) / (2.24 * pcaRound.radius);
  const px = (x) => width / 2 + unit * x;
  const py = (y) => height / 2 - unit * y;
  ctx.strokeStyle = "#d4dfd6";
  ctx.beginPath();
  ctx.moveTo(10, py(0));
  ctx.lineTo(width - 10, py(0));
  ctx.moveTo(px(0), 10);
  ctx.lineTo(px(0), height - 10);
  ctx.stroke();
  const axes = roundPassed ? pcaRound.axes.map(({ axis }) => axis) : [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  axes.forEach((axis, i) => {
    const [x, y] = rotate(axis.map((value) => value * pcaRound.radius * 0.82));
    if (Math.hypot(x, y) * unit < 8) return;
    ctx.strokeStyle = colors[i];
    ctx.fillStyle = colors[i];
    ctx.beginPath();
    ctx.moveTo(px(0), py(0));
    ctx.lineTo(px(x), py(y));
    ctx.stroke();
    ctx.fillText(roundPassed ? "PC" + (i + 1) : ["X", "Y", "Z"][i], px(x) + 3, py(y) - 5);
  });
  const ordered = points.sort((a, b) => a.xyz[2] - b.xyz[2]);
  for (const { xyz: [x, y, z], part } of ordered) {
    ctx.globalAlpha = 0.60 + 0.26 * z / pcaRound.radius;
    ctx.fillStyle = objectColors[part];
    ctx.beginPath();
    ctx.arc(px(x), py(y), 1.45 + 0.35 * z / pcaRound.radius, 0, Math.PI * 2);
    ctx.fill();
  }
  ctx.globalAlpha = 1;
}

function alignmentScore(yaw, pitch, roll) {
  const facing = rotateView(pcaRound.axes[2].axis, yaw, pitch, roll)[2];
  const angle = Math.acos(Math.min(1, Math.abs(facing))) * 180 / Math.PI;
  // Give the highest score within 3° so the one-degree controls can reach it reliably.
  return angle <= 3 ? 100 : Math.min(99, Math.round(100 * (90 - angle) / 87));
}

function retainedVariance(yaw, pitch, roll) {
  // The screen retains all variance except the component along viewing depth.
  const hiddenVariance = pcaRound.axes.reduce((sum, { variance, axis }) =>
    sum + variance * rotateView(axis, yaw, pitch, roll)[2] ** 2, 0);
  return (100 * (1 - hiddenVariance / pcaRound.total)).toFixed(2) + "%";
}

function clearAlignmentResult() {
  alignmentResult.hidden = true;
  $("#view-variance").textContent = "";
  $("#alignment-score").textContent = "";
  $("#pca-game-status").textContent = "Rotate toward the most spread-out view, then check your alignment.";
}

function orientationChanged() {
  if (!alignmentResult.hidden) clearAlignmentResult();
  drawCloud();
}

for (const slider of [turn, tilt, rollControl]) slider.addEventListener("input", orientationChanged);
startPcaChallenges.addEventListener("click", () => {
  roundIndex = 1;
  newPcaRound();
  turn.focus();
});
checkPca.addEventListener("click", () => {
  if (roundPassed) {
    roundIndex = (roundIndex + 1) % rounds.length;
    newPcaRound();
    return;
  }
  const yaw = Number(turn.value) * Math.PI / 180;
  const pitch = Number(tilt.value) * Math.PI / 180;
  const roll = Number(rollControl.value) * Math.PI / 180;
  const score = alignmentScore(yaw, pitch, roll);
  $("#view-variance").textContent = retainedVariance(yaw, pitch, roll);
  $("#alignment-score").textContent = score + " / 100";
  alignmentResult.hidden = false;
  if (roundIndex === 0) {
    practiceReading.hidden = true;
    startPcaChallenges.hidden = false;
    $("#pca-game-status").textContent = "Practice score " + score +
      " out of 100. Keep practicing or start the challenges.";
    return;
  }
  if (score < passingPcaScore) {
    $("#pca-game-status").textContent = "Scored " + score + " out of 100. Try another view.";
    return;
  }
  turn.disabled = tilt.disabled = rollControl.disabled = roundPassed = true;
  $("#pca-round-progress").value = roundIndex;
  const last = roundIndex === rounds.length - 1;
  if (last) {
    markPracticalTask("object");
    pcaNextChapter.hidden = false;
  }
  $("#pca-game-status").textContent = "Scored " + score + " out of 100. " +
    (last ? "✓ PCA object challenge completed." : "Passed. PC1 and PC2 are now marked on the object.");
  checkPca.textContent = last ? "Play again" : "Next object";
  drawCloud();
});
let drag = null;
cloudCanvas.addEventListener("pointerdown", (event) => {
  if (roundPassed) return;
  drag = { x: event.clientX, y: event.clientY, yaw: Number(turn.value), pitch: Number(tilt.value) };
  cloudCanvas.setPointerCapture(event.pointerId);
});
cloudCanvas.addEventListener("pointermove", (event) => {
  if (!drag || roundPassed) return;
  const angle = drag.yaw + (event.clientX - drag.x) * 0.8;
  turn.value = ((angle + 540) % 360 + 360) % 360 - 180;
  tilt.value = Math.max(-90, Math.min(90, drag.pitch + (event.clientY - drag.y) * 0.8));
  orientationChanged();
});
cloudCanvas.addEventListener("lostpointercapture", () => { drag = null; });
newPcaRound();

function drawScatter(element, points, groups, labels, xLabel, yLabel, options = {}) {
  const { context: ctx, width, height } = canvasFrame(element);
  const legendWidth = labels.reduce((sum, label) => sum + ctx.measureText(label).width + 20, 0);
  const wrappedLegend = legendWidth > width - 16;
  const left = 42, right = width - 18, top = wrappedLegend ? 54 : 36, bottom = height - 38;
  const extent = options.extent || points;
  const xs = extent.map((point) => point[0]);
  const ys = extent.map((point) => point[1]);
  const spanX = Math.max(0.1, Math.max(...xs.map(Math.abs))) * 1.12;
  const spanY = Math.max(0.1, Math.max(...ys.map(Math.abs))) * 1.12;
  const scaleX = (right - left) / (2 * spanX);
  const scaleY = (bottom - top) / (2 * spanY);
  const equalUnit = Math.min(scaleX, scaleY);
  const x = (value) => (left + right) / 2 + value * (options.equalScale ? equalUnit : scaleX);
  const y = (value) => (top + bottom) / 2 - value * (options.equalScale ? equalUnit : scaleY);
  ctx.strokeStyle = "#d8e1da";
  ctx.strokeRect(left, top, right - left, bottom - top);
  ctx.beginPath();
  ctx.moveTo(x(0), top);
  ctx.lineTo(x(0), bottom);
  ctx.moveTo(left, y(0));
  ctx.lineTo(right, y(0));
  ctx.stroke();
  points.forEach(([a, b], i) => {
    ctx.globalAlpha = options.highlighted && !options.highlighted[i] ? 0.18 : 1;
    ctx.fillStyle = colors[labels.indexOf(groups[i])] || "#68756f";
    ctx.beginPath();
    ctx.arc(x(a), y(b), 3.2, 0, Math.PI * 2);
    ctx.fill();
  });
  ctx.globalAlpha = 1;
  for (const { point: [a, b], label } of options.vectors || []) {
    const endX = x(a), endY = y(b);
    const angle = Math.atan2(endY - y(0), endX - x(0));
    ctx.strokeStyle = ctx.fillStyle = "#493662";
    ctx.beginPath();
    ctx.moveTo(x(0), y(0));
    ctx.lineTo(endX, endY);
    for (const offset of [-0.5, 0.5]) {
      ctx.moveTo(endX, endY);
      ctx.lineTo(endX - 7 * Math.cos(angle + offset), endY - 7 * Math.sin(angle + offset));
    }
    ctx.stroke();
    ctx.fillText(label, endX + 4, endY - 4);
  }
  for (const [i, label] of (options.pointLabels || []).entries()) {
    ctx.fillStyle = "#294740";
    ctx.fillText(label, x(points[i][0]) + 4, y(points[i][1]) - 3);
  }
  for (const [i, [a, b]] of (options.centers || []).entries()) {
    if (options.filledCenters) {
      const px = x(a), py = y(b);
      ctx.beginPath();
      ctx.moveTo(px, py - 7); ctx.lineTo(px + 7, py);
      ctx.lineTo(px, py + 7); ctx.lineTo(px - 7, py);
      ctx.closePath();
      ctx.fillStyle = colors[i];
      ctx.strokeStyle = "white";
      ctx.lineWidth = 2;
      ctx.fill();
      ctx.stroke();
      continue;
    }
    ctx.lineWidth = 1;
    ctx.strokeStyle = colors[i];
    ctx.fillStyle = "#fff";
    ctx.fillRect(x(a) - 4, y(b) - 4, 8, 8);
    ctx.strokeRect(x(a) - 4, y(b) - 4, 8, 8);
  }
  if (options.unknown) {
    const [a, b] = options.unknown;
    ctx.fillStyle = "#fff";
    ctx.strokeStyle = "#202c28";
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.arc(x(a), y(b), 7, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();
  }
  let legendX = wrappedLegend ? 10 : (width - legendWidth) / 2;
  let legendY = 15;
  labels.forEach((label, i) => {
    const entryWidth = ctx.measureText(label).width + 20;
    if (wrappedLegend && legendX + entryWidth > width) {
      legendX = 10;
      legendY += 17;
    }
    ctx.fillStyle = colors[i];
    ctx.fillRect(legendX, legendY, 7, 7);
    ctx.fillStyle = "#294740";
    ctx.fillText(label, legendX + 10, legendY + 7);
    legendX += entryWidth;
  });
  ctx.fillStyle = "#294740";
  ctx.textAlign = "center";
  ctx.fillText(xLabel, (left + right) / 2, height - 12);
  ctx.save();
  ctx.translate(17, (top + bottom) / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText(yLabel, 0, 0);
  ctx.restore();
  return { x, y };
}

function clusterIris(points, k) {
  const squaredDistance = ([x, y], [a, b]) => (x - a) ** 2 + (y - b) ** 2;
  const nearest = (point, centers) => centers.reduce((best, center, i) =>
    squaredDistance(point, center) < squaredDistance(point, centers[best]) ? i : best, 0);
  let centers = [points[0]];
  while (centers.length < k) {
    const distanceToNearest = (point) => squaredDistance(point, centers[nearest(point, centers)]);
    centers.push(points.reduce((farthest, point) =>
      distanceToNearest(point) > distanceToNearest(farthest) ? point : farthest));
  }
  let assignment = [];
  for (let iteration = 0; iteration < 50; iteration += 1) {
    const next = points.map((point) => nearest(point, centers));
    if (next.every((group, i) => group === assignment[i])) break;
    assignment = next;
    const sums = centers.map(() => [0, 0, 0]);
    points.forEach(([x, y], i) => {
      const sum = sums[assignment[i]];
      sum[0] += x;
      sum[1] += y;
      sum[2] += 1;
    });
    centers = sums.map(([x, y, count], i) => count ? [x / count, y / count] : centers[i]);
  }
  return { assignment, centers };
}

function activeIrisBatch() {
  return ordinationExamples.iris.batches[irisBatchIndex];
}

function standardizeUsing(training) {
  const means = training[0].map((_, j) => training.reduce((sum, row) => sum + row[j], 0) / training.length);
  const deviations = means.map((mean, j) => Math.sqrt(training.reduce((sum, row) =>
    sum + (row[j] - mean) ** 2, 0) / (training.length - 1)));
  return (row) => row.map((value, j) => (value - means[j]) / (deviations[j] || 1));
}

const irisMeasurements = ordinationExamples.iris.measurements.map((row) => row.slice(0, 3));
const irisStandardized = irisMeasurements.map(standardizeUsing(irisMeasurements));
let irisPca = null;
let irisAnimation = null;
const irisExtent = Math.max(...irisStandardized.map((row) => Math.hypot(...row)));

function drawIris() {
  const { groups } = ordinationExamples.iris;
  const features = ordinationExamples.iris.features.slice(0, 3);
  const [a, b] = irisAxes;
  const rotating = !irisPca;
  const [yaw, pitch, roll] = irisAnimation || irisViewAngles();
  const axisLabels = rotating ? ["View X", "View Y"] : [a, b].map((i) =>
    "PC" + (i + 1) + " (" + (irisPca.variance[i] * 100).toFixed(1) + "%)");
  const project = (row) => rotating ? rotateView(row, yaw, pitch, roll).slice(0, 2) : [row[a], row[b]];
  const points = irisStandardized.map((row) => project(irisPca ? irisPca.project(row) : row));
  const vectors = features.map((label, j) => {
    const coordinates = irisPca ? irisPca.axes.map((axis) => axis[j]) : features.map((_, k) => Number(j === k));
    return { label, point: project(coordinates.map((value) => value * 1.8)) };
  });
  const mode = irisColorMode.value;
  let labels = mode === "species" ? [...new Set(groups)] : [];
  let pointGroups = mode === "species" ? groups : [];
  let centers;
  $("#iris-k-control").hidden = mode !== "clusters";
  if (mode === "clusters") {
    const clusters = clusterIris(points, Number(irisK.value));
    centers = clusters.centers;
    labels = centers.map((_, i) => "Cluster " + (i + 1));
    pointGroups = clusters.assignment.map((i) => labels[i]);
  }
  drawScatter(irisCanvas, points, pointGroups, labels, ...axisLabels, { centers, vectors, equalScale: true, extent: [[irisExtent, irisExtent]] });
  irisCanvas.setAttribute("aria-label", "Iris scores on " + axisLabels.join(" and "));
  $("#iris-mode-note").textContent = mode === "clusters"
    ? "K-means groups the reference points by distance on the two displayed axes. Squares mark the cluster centers. The algorithm has no species labels."
    : mode === "species" ? "The reference flowers are colored by their recorded species." :
      "Species labels are hidden. The scores are unchanged.";
  $("#iris-mode-note").textContent += irisPca
    ? " Arrows show measurement loadings, enlarged for visibility."
    : " Arrows show the original standardized measurement axes.";
  $("#iris-loadings").hidden = !irisPca;
  if (irisPca) {
    $("#iris-loadings").innerHTML = "<table><caption>Measurement loadings</caption>" +
      "<thead><tr><th>Measurement</th><th>PC1</th><th>PC2</th><th>PC3</th></tr></thead><tbody>" +
      features.map((name, j) => '<tr><th scope="row">' + name + "</th>" +
        irisPca.axes.map((axis) => "<td>" + axis[j].toFixed(3) + "</td>").join("") + "</tr>").join("") +
      "</tbody></table>";
  }
}

function drawIrisLda() {
  if ($("#lda").hidden) return;
  const { lda, groups, batches } = ordinationExamples.iris;
  const unknown = activeIrisBatch()?.scores[irisGuesses.length];
  drawScatter(irisLdaCanvas, lda.scores, groups, lda.labels, "LD1", "LD2", {
    centers: lda.centers, filledCenters: true, extent: [...lda.scores, ...batches.flatMap((batch) => batch.scores)],
    unknown, equalScale: true
  });
  irisLdaCanvas.setAttribute("aria-label", "Iris discriminant scores on LD1 and LD2" +
    (unknown ? ". Unknown flower: " + unknown.map((score) => score.toFixed(2)).join(", ") : ""));
}

function predictIrisSpecies([x, y]) {
  const { labels, centers } = ordinationExamples.iris.lda;
  const distance = ([a, b]) => (x - a) ** 2 + (y - b) ** 2;
  const nearest = centers.reduce((best, center, i) =>
    distance(center) < distance(centers[best]) ? i : best, 0);
  return labels[nearest];
}

function renderIrisBatch() {
  const batch = activeIrisBatch();
  const active = irisGuesses.length < batch.species.length;
  const progress = $("#iris-batch-progress");
  progress.value = irisGuesses.length;
  progress.hidden = false;
  $("#iris-guess").hidden = !active;
  $("#iris-batch-results").hidden = active;
  irisStartBatch.hidden = active;
  $("#iris-model-feedback").textContent = "";
  if (active) {
    $("#iris-batch-status").textContent = "Batch " + (irisBatchIndex + 1) + " · Flower " +
      (irisGuesses.length + 1) + " of " + batch.species.length;
    $("#iris-measurements").textContent = batch.measurements[irisGuesses.length].map((cm, i) =>
      ordinationExamples.iris.features[i] + " " + cm.toFixed(1) + " cm").join(" · ");
  } else {
    const correct = irisGuesses.filter((guess, i) => guess === batch.species[i]).length;
    const predictions = batch.scores.map(predictIrisSpecies);
    const modelCorrect = predictions.filter((guess, i) => guess === batch.species[i]).length;
    $("#iris-batch-status").textContent = "Your score: " + correct + "/" + batch.species.length +
      " · LDA: " + modelCorrect + "/" + batch.species.length + ".";
    irisStartBatch.textContent = irisBatchIndex === ordinationExamples.iris.batches.length - 1
      ? "Replay the first batch" : "Try 10 more unknown flowers";
    const rows = batch.species.map((species, i) => '<tr><th scope="row">' + (i + 1) +
      "</th><td>" + irisGuesses[i] + "</td><td>" + predictions[i] + "</td><td>" + species + "</td></tr>").join("");
    $("#iris-batch-results").innerHTML = "<table><caption>Your guesses, LDA predictions, and recorded species</caption>" +
      "<thead><tr><th>Flower</th><th>Your guess</th><th>LDA prediction</th><th>Recorded species</th></tr></thead>" +
      "<tbody>" + rows + "</tbody></table>";
  }
  drawIrisLda();
}

irisStartBatch.addEventListener("click", () => {
  irisBatchIndex = (irisBatchIndex + 1) % ordinationExamples.iris.batches.length;
  irisGuesses = [];
  renderIrisBatch();
  $("#iris-guess button").focus({ preventScroll: true });
});
$("#iris-model-guess").addEventListener("click", () => {
  const unknown = activeIrisBatch()?.scores[irisGuesses.length];
  if (unknown) $("#iris-model-feedback").textContent = "LDA predicts Iris " + predictIrisSpecies(unknown) + ".";
});
for (const button of irisGuessButtons) {
  button.addEventListener("click", () => {
    if (!activeIrisBatch() || irisGuesses.length >= activeIrisBatch().species.length) return;
    irisGuesses.push(button.dataset.irisGuess);
    renderIrisBatch();
    if (!irisStartBatch.hidden) irisStartBatch.focus({ preventScroll: true });
  });
}
window.addEventListener("keydown", (event) => {
  if ($("#lda").hidden || $("#iris-guess").hidden || event.repeat ||
      event.altKey || event.ctrlKey || event.metaKey || event.shiftKey) return;
  const button = irisGuessButtons[Number(event.key) - 1];
  if (!["1", "2", "3"].includes(event.key) || !button) return;
  event.preventDefault();
  button.click();
});
for (const control of [irisColorMode, irisK]) control.addEventListener("change", drawIris);

const irisAngles = $("#iris-angle-controls");
const irisYaw = $("#iris-y");
const irisPitch = $("#iris-x");
const irisFit = $("#iris-fit");
let irisDrag = null;

function irisViewAngles() {
  return [Number(irisYaw.value), Number(irisPitch.value), 0].map((angle) => angle * Math.PI / 180);
}

function setIrisPca(model) {
  irisPca = model;
  $("#iris-pc-controls").hidden = $("#iris-raw").hidden = !model;
  irisFit.hidden = Boolean(model);
  irisFit.disabled = false;
  irisAngles.hidden = Boolean(model);
  irisCanvas.classList.toggle("rotatable", !model);
  drawIris();
}

irisFit.addEventListener("click", () => {
  const model = postPca(irisStandardized, 3);
  const [a, b, c] = model.axes;
  // A camera rotation needs a right-handed basis. Flipping PC3 preserves the PCA.
  const determinant = a[0] * (b[1] * c[2] - b[2] * c[1]) -
    a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
  if (determinant < 0) c.forEach((value, i) => { c[i] = -value; });
  const start = irisViewAngles();
  const target = [Math.asin(Math.max(-1, Math.min(1, a[2]))),
    Math.atan2(-b[2], c[2]), Math.atan2(-a[1], a[0])];
  const changes = target.map((value, i) => Math.atan2(Math.sin(value - start[i]), Math.cos(value - start[i])));
  irisFit.disabled = true;
  irisAngles.hidden = true;
  irisCanvas.classList.remove("rotatable");
  document.querySelector('[data-iris-pcs="0,1"]').click();
  if (window.matchMedia("(prefers-reduced-motion: reduce)").matches) {
    setIrisPca(model);
    return;
  }
  const began = performance.now();
  function frame(now) {
    const progress = Math.min(1, (now - began) / 900);
    const eased = progress * progress * (3 - 2 * progress);
    irisAnimation = start.map((value, i) => value + eased * changes[i]);
    if (progress < 1) {
      if (!$("#iris").hidden) drawIris();
      requestAnimationFrame(frame);
    } else {
      irisAnimation = null;
      setIrisPca(model);
    }
  }
  requestAnimationFrame(frame);
});
$("#iris-raw").addEventListener("click", () => setIrisPca(null));
irisAngles.addEventListener("input", drawIris);
irisCanvas.addEventListener("pointerdown", (event) => {
  if (irisPca || irisFit.disabled) return;
  irisDrag = { x: event.clientX, y: event.clientY, yaw: Number(irisYaw.value), pitch: Number(irisPitch.value) };
  irisCanvas.setPointerCapture(event.pointerId);
});
irisCanvas.addEventListener("pointermove", (event) => {
  if (!irisDrag || irisFit.disabled || irisPca) return;
  const yaw = irisDrag.yaw + (event.clientX - irisDrag.x) * 0.8;
  const pitch = irisDrag.pitch + (event.clientY - irisDrag.y) * 0.8;
  irisYaw.value = ((yaw % 360 + 540) % 360) - 180;
  irisPitch.value = ((pitch % 360 + 540) % 360) - 180;
  drawIris();
});
irisCanvas.addEventListener("lostpointercapture", () => { irisDrag = null; });

for (const button of all("[data-iris-pcs]")) {
  button.addEventListener("click", () => {
    irisAngles.hidden = true;
    irisAxes = button.dataset.irisPcs.split(",").map(Number);
    for (const tab of all("[data-iris-pcs]")) tab.setAttribute("aria-pressed", String(tab === button));
    if (irisPca) drawIris();
  });
}

function renderDapcExample(example, target) {
  const pct = (value) => value.toFixed(1) + "%";
  const showAScore = example.aBest !== undefined;
  const validationRows = example.candidates.map(({ pcs, accuracy, aScore }) =>
    '<tr' + (pcs === example.best ? ' class="model-selected"' : "") + '><th scope="row">' +
    pcs + "</th><td>" + pct(accuracy) + "</td>" + (showAScore ? "<td>" + aScore.toFixed(1) + "</td>" : "") + "</tr>").join("");
  const confusionColumns = example.labels.map((label) => "<th scope='col'>" + label + "</th>").join("");
  const confusionRows = example.confusion.map((row, i) => '<tr><th scope="row">' + example.labels[i] +
    "</th>" + row.map((count) => "<td>" + count + "</td>").join("") + "</tr>").join("");
  target.innerHTML =
    "<p>Choose the PC count using five-fold cross-validation on " + example.n_train + " training individuals.</p>" +
    '<div class="table-wrap"><table><caption>Training cross-validation</caption>' +
    "<thead><tr><th>PCs retained</th><th>Validation accuracy</th>" +
    (showAScore ? "<th>A-score (percentage points)</th>" : "") + "</tr></thead>" +
    "<tbody>" + validationRows + "</tbody></table></div>" +
    (showAScore ? "<p>The highest A-score occurs at <strong>" + example.aBest +
      " PCs</strong>. It subtracts the mean fitted accuracy over 20 label shuffles from fitted accuracy with the real labels. The held-out test below uses the cross-validation choice.</p>" : "") +
    "<p><strong>" + example.best + " PCs selected.</strong> Accuracy on " + example.n_test +
    " held-out individuals was <strong>" + pct(example.test_accuracy) + "</strong>.</p>" +
    '<div class="table-wrap"><table><caption>Held-out confusion matrix</caption><thead><tr>' +
    '<th scope="col">Observed ↓ / Predicted →</th>' + confusionColumns + "</tr></thead><tbody>" +
    confusionRows + "</tbody></table></div>" +
    (example.scores?.[0].length >= 2
      ? '<canvas id="iris-dapc" role="img" aria-label="Iris held-out discriminant scores"></canvas>' : "");
  drawIrisDapc();
}

function drawIrisDapc() {
  const element = $("#iris-dapc");
  if (!element || $("#lda").hidden) return;
  const { scores, observed, labels } = irisDapcResult;
  drawScatter(element, scores, observed, labels, "LD1", "LD2");
}

function drawOrdinationDemos() {
  if (!$("#ordinate").hidden) drawCloud();
  if (!$("#iris").hidden) drawIris();
  drawIrisLda();
  drawIrisDapc();
}

window.addEventListener("hashchange", drawOrdinationDemos);
window.addEventListener("resize", drawOrdinationDemos);
let irisDapcResult;
$("#iris-dapc-optimize").addEventListener("click", () => {
  const { measurements, groups } = ordinationExamples.iris;
  const labels = [...new Set(groups)];
  const bySpecies = labels.map((label) => groups.flatMap((group, i) => group === label ? [i] : []));
  const test = bySpecies.flatMap((rows) => rows.filter((_, i) => i % 4 === 0));
  const folds = Array.from({ length: 5 }, (_, fold) => bySpecies.flatMap((rows) =>
    rows.filter((_, i) => i % 4 !== 0).filter((_, i) => i % 5 === fold)));
  const training = folds.flat();
  function fit(indices, pcs) {
    const rows = indices.map((i) => measurements[i]);
    const scale = standardizeUsing(rows);
    const pca = postPca(rows.map(scale), pcs);
    const project = (i) => pca.project(scale(measurements[i]));
    const model = postDiscriminant(indices.map(project), indices.map((i) => labels.indexOf(groups[i])), labels.length);
    return { predict: (i) => model.classify(project(i)), scores: (i) => model.project(project(i)) };
  }
  const scaleFull = standardizeUsing(training.map((i) => measurements[i]));
  const scaledFull = training.map((i) => scaleFull(measurements[i]));
  const pcaFull = postPca(scaledFull, 4);
  const fullScores = scaledFull.map(pcaFull.project);
  const realLabels = training.map((i) => labels.indexOf(groups[i]));
  const random = seededRandom(42);
  const shuffledLabels = Array.from({ length: 20 }, () => {
    const shuffled = realLabels.slice();
    for (let i = shuffled.length - 1; i > 0; i -= 1) {
      const j = Math.floor(random() * (i + 1));
      [shuffled[i], shuffled[j]] = [shuffled[j], shuffled[i]];
    }
    return shuffled;
  });
  const candidates = [1, 2, 3, 4].map((pcs) => {
    let correct = 0;
    for (const [fold, validation] of folds.entries()) {
      const model = fit(folds.filter((_, i) => i !== fold).flat(), pcs);
      correct += validation.filter((i) => labels[model.predict(i)] === groups[i]).length;
    }
    const scores = fullScores.map((row) => row.slice(0, pcs));
    const fittedAccuracy = (assignments) => {
      const model = postDiscriminant(scores, assignments, labels.length);
      return 100 * scores.filter((row, i) => model.classify(row) === assignments[i]).length / scores.length;
    };
    const chance = shuffledLabels.reduce((sum, assignment) =>
      sum + fittedAccuracy(assignment), 0) / shuffledLabels.length;
    return { pcs, accuracy: 100 * correct / training.length, aScore: fittedAccuracy(realLabels) - chance };
  });
  const best = candidates.reduce((choice, current) => current.accuracy > choice.accuracy ? current : choice).pcs;
  const final = fit(training, best);
  const confusion = labels.map(() => labels.map(() => 0));
  for (const i of test) confusion[labels.indexOf(groups[i])][final.predict(i)] += 1;
  const aBest = candidates.reduce((choice, current) => current.aScore > choice.aScore ? current : choice).pcs;
  irisDapcResult = { candidates, best, aBest, labels, confusion, n_train: training.length, n_test: test.length,
    test_accuracy: 100 * confusion.reduce((sum, row, i) => sum + row[i], 0) / test.length,
    observed: test.map((i) => groups[i]), scores: test.map(final.scores) };
  renderDapcExample(irisDapcResult, $("#dapc-validation"));
});
renderDapcExample(ordinationExamples.spruceDapc, $("#spruce-dapc-validation"));
drawOrdinationDemos();
