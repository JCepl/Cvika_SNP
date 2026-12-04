"use strict";

function fitPca(rows, components) {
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

function fitDiscriminant(training, groups, count) {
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
  const ld = fitPca(centers, 2);
  return {
    project: (row) => ld.project(whiten(row)),
    classify: (row) => {
      const transformed = whiten(row);
      const distances = centers.map((center) => center.reduce((sum, value, j) => sum + (value - transformed[j]) ** 2, 0));
      return distances.indexOf(Math.min(...distances));
    }
  };
}

function tuneDapc(rows, groups, sample, populations) {
  const candidates = [1, 2, 4, 8];
  const correct = candidates.map(() => 0);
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
    const fit = fitPca(train, candidates.at(-1));
    const trainingScores = train.map(fit.project);
    const validationScores = validation.map(fit.project);
    candidates.forEach((count, j) => {
      if (count > fit.axes.length || correct[j] === null) {
        correct[j] = null;
        return;
      }
      const lda = fitDiscriminant(trainingScores.map((row) => row.slice(0, count)), trainGroups, populations);
      validationScores.forEach((row, i) => {
        if (lda.classify(row.slice(0, count)) === validationGroups[i]) {
          correct[j] += 1;
        }
      });
    });
  }
  const scores = candidates.flatMap((count, i) =>
    correct[i] === null ? [] : [{ count, accuracy: correct[i] / rows.length }]);
  return scores;
}
