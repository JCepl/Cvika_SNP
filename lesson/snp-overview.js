"use strict";

const chipDemo = $("#chip-demo");
const chipArray = $("#chip-array");
const chipGenotype = $("#chip-genotype");
const chipScanner = $("#chip-scanner");
const chipPair = 19;
const chipExamples = ["CC", "CT", "TT", "CT", "CC", "TT", "CC"];

chipArray.innerHTML = Array.from({ length: 48 }, (_, index) =>
  '<span class="chip-array-pair' + (index === chipPair ? ' chip-array-focus' : '') +
  '" aria-hidden="true"><i></i><i></i></span>').join("");
const chipSpots = [...chipArray.querySelectorAll(".chip-array-pair")];

function renderChipOverview() {
  const genotype = chipGenotype.value;
  const scanning = chipScanner.checked;
  chipDemo.classList.toggle("scanner-on", scanning);
  chipSpots.forEach((pair, index) => {
    const sample = index === chipPair ? genotype : chipExamples[index % chipExamples.length];
    ["C", "T"].forEach((allele, i) => {
      pair.children[i].classList.toggle("has-match", sample.includes(allele));
    });
  });
  const probes = [
    { allele: "C", sample: "AGCTGA", probe: "TCGACT" },
    { allele: "T", sample: "AGTTGA", probe: "TCAACT" }
  ];
  for (const { allele, sample, probe } of probes) {
    const panel = $("#chip-probe-" + allele.toLowerCase());
    const bound = genotype.includes(allele);
    panel.classList.toggle("has-match", bound);
    const highlight = (sequence) => sequence.slice(0, 2) + "<mark>" + sequence[2] + "</mark>" + sequence.slice(3);
    panel.querySelector("[data-probe-dna]").innerHTML = bound
      ? '<code aria-label="Bound sample DNA">' + highlight(sample) + '</code><span aria-hidden="true">││││││</span>'
      + '<code aria-label="Chip probe">' + highlight(probe) + '</code>'
      : '<small>No matching DNA</small><span aria-hidden="true">&nbsp;</span><code aria-label="Chip probe">' + highlight(probe) + '</code>';
    panel.querySelector("[data-probe-status]").textContent = (bound ? "DNA bound" : "No DNA bound") +
      (scanning ? (bound ? " · bright" : " · dark") : "");
  }
  $("#chip-call").textContent = scanning
    ? "Genotype call: " + genotype.split("").join("/") + "."
    : "DNA binding is shown above. Turn on the scanner to see the fluorescent signals and call the genotype.";
}

chipGenotype.addEventListener("change", renderChipOverview);
chipScanner.addEventListener("change", renderChipOverview);
renderChipOverview();
