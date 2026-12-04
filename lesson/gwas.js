"use strict";

function logGamma(value) {
  const coefficients = [676.5203681218851, -1259.1392167224028, 771.3234287776531,
    -176.6150291621406, 12.50734327868691, -0.1385710952657201, 0.000009984369578019572,
    0.0000001505632735149312];
  const z = value - 1;
  let sum = 0.9999999999998099;
  for (let i = 0; i < coefficients.length; i += 1) sum += coefficients[i] / (z + i + 1);
  const t = z + coefficients.length - 0.5;
  return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(sum);
}

function betaFraction(a, b, x) {
  const tiny = 1e-30;
  const nonzero = (value) => Math.abs(value) < tiny ? tiny : value;
  let c = 1;
  let d = 1 / nonzero(1 - (a + b) * x / (a + 1));
  let result = d;
  for (let m = 1; m <= 200; m += 1) {
    const k = 2 * m;
    const terms = [m * (b - m) * x / ((a + k - 1) * (a + k)),
      -(a + m) * (a + b + m) * x / ((a + k) * (a + k + 1))];
    for (const term of terms) {
      d = 1 / nonzero(1 + term * d);
      c = nonzero(1 + term / c);
      result *= d * c;
    }
    if (Math.abs(d * c - 1) < 1e-12) break;
  }
  return result;
}

function twoSidedT(t, df) {
  const x = df / (df + t * t);
  if (x === 0 || x === 1) return x;
  const a = df / 2, b = 0.5;
  const front = Math.exp(logGamma(a + b) - logGamma(a) - logGamma(b) +
    a * Math.log(x) + b * Math.log1p(-x));
  const result = x < (a + 1) / (a + b + 2)
    ? front * betaFraction(a, b, x) / a
    : 1 - front * betaFraction(b, a, 1 - x) / b;
  return Math.max(0, Math.min(1, result));
}

function meanWithin(values, groupIds, groupSizes) {
  const sums = new Float64Array(groupSizes.length);
  for (let i = 0; i < values.length; i += 1) sums[groupIds[i]] += values[i];
  return values.map((value, i) => value - sums[groupIds[i]] / groupSizes[groupIds[i]]);
}

function sumProducts(x, y) {
  let total = 0;
  for (let i = 0; i < x.length; i += 1) total += x[i] * y[i];
  return total;
}

function prepareAssociation(response, groupIds, groupCount, temperature = null) {
  const groupSizes = new Uint16Array(groupCount);
  for (const group of groupIds) groupSizes[group] += 1;
  const centered = meanWithin(response, groupIds, groupSizes);
  const covariate = temperature && meanWithin(temperature, groupIds, groupSizes);
  const tempSS = covariate ? sumProducts(covariate, covariate) : 0;
  if (tempSS > 1e-12) {
    const slope = sumProducts(centered, covariate) / tempSS;
    for (let i = 0; i < centered.length; i += 1) centered[i] -= slope * covariate[i];
  }
  const phenotypeSS = sumProducts(centered, centered);
  const df = response.length - groupCount - (tempSS > 1e-12 ? 1 : 0) - 1;
  return (genotype) => {
    const centeredGenotype = meanWithin(genotype, groupIds, groupSizes);
    let genotypeSS = sumProducts(centeredGenotype, centeredGenotype);
    if (tempSS > 1e-12) genotypeSS -= sumProducts(centeredGenotype, covariate) ** 2 / tempSS;
    if (genotypeSS <= 1e-10 || phenotypeSS <= 1e-10 || df <= 0) return null;
    const covariance = sumProducts(centeredGenotype, centered);
    const residual = Math.max(0, phenotypeSS - covariance * covariance / genotypeSS);
    const t = Math.abs(covariance) * Math.sqrt(df / (genotypeSS * Math.max(residual, 1e-30)));
    return { effect: covariance / genotypeSS, p: twoSidedT(t, df) };
  };
}

function sampleGenotypes(run, locus, perStand) {
  const { n, populations, seed } = run.settings;
  const random = seededRandom(seed ^ Math.imul(locus + 1, 0x4F1BBCDD));
  const dosage = new Float64Array(populations * perStand);
  for (let stand = 0; stand < populations; stand += 1) {
    let remaining = 2 * n;
    let alt = run.counts[stand][locus];
    for (let i = 0; i < 2 * perStand; i += 1) {
      const draw = Number(random() < alt / remaining);
      dosage[stand * perStand + Math.floor(i / 2)] += draw;
      remaining -= 1;
      alt -= draw;
    }
  }
  return dosage;
}

function scanClimateSnps(run, predictor) {
  const { n, populations, loci, landscape } = run.settings;
  const climate = Float64Array.from(landscape.stands, (stand) => stand[predictor]);
  const groups = new Uint16Array(populations);
  const markers = [];
  for (let locus = 0; locus < loci; locus += 1) {
    const frequencies = Float64Array.from(run.counts, (counts) => counts[locus] / (2 * n));
    const fit = prepareAssociation(frequencies, groups, 1)(climate);
    if (!fit) continue;
    const frequency = frequencies.reduce((sum, p) => sum + p, 0) / populations;
    markers.push({ effect: 100 * fit.effect, p: fit.p, locus, maf: Math.min(frequency, 1 - frequency) });
  }
  return markers;
}

function associationCards(markers, unit, planted, cutoff) {
  if (!markers.length) return "<p>No markers could be tested in this model.</p>";
  const best = [...markers].sort((a, b) => a.p - b.p).slice(0, 8);
  const score = (p) => Math.max(0, -Math.log10(Math.max(1e-300, p)));
  const max = Math.max(1, score(best[0].p));
  return '<h4>Strongest associations</h4><div class="qtl-cards">' +
    best.map(({ locus, p, effect, maf, chromosome, position }) => '<div class="qtl-card"><strong>SNP ' + (locus + 1) +
      (planted.has(locus) ? ' · QTL' : '') + '</strong>' +
      (chromosome ? '<small>Chr ' + chromosome + ' · ' + position + ' cM</small>' : '') + '<meter class="association-meter" min="0" max="' + max +
      '" value="' + score(p) + '" aria-label="Negative log ten p-value"></meter><small>p ' +
      (p === 0 ? '&lt; 1e−300' : '= ' + p.toExponential(2)) +
      (p < cutoff ? ' · significant' : '') + '</small><small>' + effect.toFixed(2) + ' ' + unit +
      ' · MAF ' + maf.toFixed(3) + '</small></div>').join("") + '</div>';
}
