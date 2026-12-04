"use strict";

// Exact 240-base fragments of public Pinus radiata GenBank records.
const radiataSequencePool = [
  {
    "accession": "AY639654.2",
    "description": "cellulose synthase catalytic subunit (CesA1) mRNA, complete cds",
    "start": 1817,
    "end": 2056,
    "sequence": "CCAATGCTCCATTTATGCTGAATCTGGATTGTGATCACTACATTAACAACAGCAAGGCAATCAGGGAAGGCATGTGCTTTATGATGGATCCTCAGGTTGGGAGAAAAGTCTGTTATGTCCAATTCCCTCAGAGATTCGATGGTATTGATCGCAATGACCGTTACGCCAATCGAAACACCGTATTCTTTGATATCAACATGAAAGGTCTGGATGGAATTCAAGGGCCTGTATATGTGGGAA"
  },
  {
    "accession": "AY262820.1",
    "description": "cellulose synthase (CesA10) mRNA, complete cds",
    "start": 2095,
    "end": 2334,
    "sequence": "AAGGTCCGAATCAATGCTCTTGTTGCTAAAGCTCAGAAGGTTCCTGAAGAAGGCTGGATTATGCAAGATGGAACACCTTGGCCTGGAAATAATACCCGGGACCATCCTGGGATGATACAGGTGTTCTTAGGTCATAGTGGTGGGCTTGACACCGATGGCAATGAACTACCTCGACTTGTATATGTTTCTCGTGAAAAGAGACCTGGTTTTGAACACCACAAAAAAGCTGGTGCAATGAAT"
  },
  {
    "accession": "KT026466.1",
    "description": "expansin A1 (EXPA1) mRNA, complete cds",
    "start": 686,
    "end": 925,
    "sequence": "CAACACTGGTTGGCAGGAAATGTCACGCAACTGGGGACAGAATTGGCAGAGCAACTCCTATTTGAATGGGCAGAGTCTTTCCTTCCGAGTCACCACCAGCGATGGCAGGACTGTCACTTCCTATAACGTCGCCCCTACAAATTGGCAATTCGGGCAGACATTTGAAGGATTACAAATATAATGTCCATGTTTAACGTAGTAGTAACGAAGCCGAGGGGATGCAATAATGTCTAGTTGTTG"
  },
  {
    "accession": "KT026465.1",
    "description": "expansin B1 (EXPB1) mRNA, complete cds",
    "start": 650,
    "end": 889,
    "sequence": "AGAAACCTGTAACTGTGGTCATTACTGATGAATGCCCAGGAGGATACTGTGCGTTCGGTAGAACACATTTTGATCTGAGTGGGGCTGCGTTTGGTCGTATGGCCACAAATGGTAAAACCCCAGCGCTTCTCAACACTGGAGAGCTCCCAGTTCTTTACAGACGGACATTGTGCGAATATCCGGGGAAGAATATAACTTTCCATGTGACCGAAGGCTCCACGGCCTATTGGTTCTCCATAC"
  },
  {
    "accession": "KF704817.1",
    "description": "chalcone synthase (CHS) mRNA, complete cds",
    "start": 656,
    "end": 895,
    "sequence": "AGAACAATAGGGGAGCTCGGGTTCTGGTCGTCTGCAGTGAAATAACAGCCGTTACCTTCCGTGGTCCGTCCGACACTCACCTAGACAGTATGGTCGGCCAAGCTCTCTTTGGCGACGGTGCGGCCGCCCTCATCATCGGAGCCGATCCCGTTCCTGAGGTGGAGAAGCCGTGTTTCGAGCTGATATGGACTGCTCAGACAATTCTTCCTGACAGCGACGGAGCCATTGACGGGCACCTGA"
  },
  {
    "accession": "EU393745.1",
    "description": "isolate 96 terpene synthase protein-like gene, partial sequence",
    "start": 110,
    "end": 349,
    "sequence": "ACACCGACAAAATCCAAACGGAACAAGATGTATCAAGAGGCCGTGGTAAAGGTCAGTAAAAACTAATTGAAACAAGAACAATCAGAAATAAAGATGACTCATCCCTTCAATGACTAATCCAATATTCCGGAATGTTCGTGGAGACACATGTCCAATCTCTTCCCTCGAGTGTCCTGAAGCATTTTCGTGGTCTCTAAATTCCCAAAATCGTTCTACAGTTGTCTGCTTCCCGCCTGCTGT"
  },
  {
    "accession": "U62394.1",
    "description": "cinnamyl alcohol dehydrogenase (CAD) mRNA, complete cds",
    "start": 579,
    "end": 818,
    "sequence": "TTACAGTTTTCAGCCCAATGAAGCATTTCGCCATGACAGAGCCCGGGAAGAAATGTGGGATTTTGGGTTTAGGAGGCGTGGGGCACATGGGTGTCAAGATTGCCAAAGCCTTTGGACTCCACGTGACGGTTATCAGTTCGTCTGATAAAAAGAAAGAAGAAGCCATGGAAGTCCTCGGCGCCGATGCTTATCTTGTTAGCAAGGATACTGAAAAGATGATGGAAGCAGCAGAGAGCCTAG"
  },
  {
    "accession": "EU301702.1",
    "description": "laccase gene, partial sequence",
    "start": 573,
    "end": 812,
    "sequence": "AGGTGGGGAAACTAATCTTCTACGTGTTATCAACGCTGCACTCAATACTGACCTATTCTTCTCCATTGCTAGCCACACAATGACAGTTGTCGCTGTGGATGCCTTGTATACAAGACCTTTTCAGACGAATGTTCTGATGCTCGGCCCCGGCCAGACAACAGACATACTTCTCACTGCCAATCAGGCTACAGGTAGATACTACATGGCTGCTCGAGCATATTCCAGCGGGCAAGGAGTTCC"
  },
  {
    "accession": "EU301696.1",
    "description": "chitinase gene, partial sequence",
    "start": 221,
    "end": 460,
    "sequence": "ATGGTGGGGAAGTGGGTTTCTACAAAGAATGATACGGAGGCGTTGAGACTTCCTGGCTTTGGCATGACCATCAACATTCTCAAGGCAGATGCCGAATGTGGAACCGACTCCGATGATAAGCAGATGAACACGAGAATTGCACATTACCTCGACTTTCCTGACCACATGGACGTCGGTCGAGAAAATGCTGGTGACAATGTCGACTGCTCAGAGCAAAAAGTTCTGAATCCTTCCTCCTCC"
  },
  {
    "accession": "U90341.1",
    "description": "chalcone synthase homolog PrChS1 mRNA, complete cds",
    "start": 615,
    "end": 854,
    "sequence": "CTGGCCACGTCGGAGACCACGATTCTCGGCTTCCGGCCGCCAAACCCCGAACGACCGTACGACCTTGTCGGCGCCGCTCTCTTCGGCGACGGCGCGGCGGCGATGGTGTTGGGCACCGACCCGCGGCCGGAAGCAGGCGAGCAGGGGTTCCTGGAGCTCGACTGGGCGGTGCAGCAGTTCCTGCCGGACACCCACGGCACGATCAACGGGCGGCTGACGGAGGAGGGCATCAACTTCAAG"
  }
];

const radiataSequence = $("#blast-sequence");
const blastAnnotation = $("#blast-function");
let radiataQueryIndex = -1;

function assignRadiataQuery() {
  const available = radiataSequencePool.length - Number(radiataQueryIndex >= 0);
  const draw = Math.floor(Math.random() * available);
  radiataQueryIndex = radiataQueryIndex >= 0 && draw >= radiataQueryIndex ? draw + 1 : draw;
  const record = radiataSequencePool[radiataQueryIndex];
  const query = [...record.sequence];
  const alternate = { A: "G", G: "A", C: "T", T: "C" };
  const edits = [24, 58, 91, 119, 158, 197].map((i) => {
    const original = query[i];
    query[i] = alternate[original];
    return (i + 1) + " " + original + "→" + query[i];
  });
  radiataSequence.value = query.join("").match(/.{1,60}/g).join("\n");
  $("#blast-answer-description").textContent = record.accession + " · " + record.description +
    " · bases " + record.start + "–" + record.end + " of the deposited sequence. " +
    "The teaching query has six hypothetical substitutions: " + edits.join(", ") +
    ". Position 120 is the candidate SNP. The other five differences represent background variation.";
  $("#blast-record").href = "https://www.ncbi.nlm.nih.gov/nuccore/" + record.accession;
}

$("#blast-copy").addEventListener("click", async () => {
  radiataSequence.select();
  try {
    await navigator.clipboard.writeText(radiataSequence.value);
    $("#blast-copy-status").textContent = "Sequence copied.";
  } catch {
    $("#blast-copy-status").textContent = "Sequence selected. Press Ctrl+C or ⌘C to copy.";
  }
});
$("#blast-start").addEventListener("click", (event) => {
  assignRadiataQuery();
  blastAnnotation.value = "";
  $("#blast-answer").open = false;
  $("#blast-copy-status").textContent = "";
  $("#blast-task-feedback").textContent = "";
  $("#blast-run").hidden = false;
  event.currentTarget.textContent = "Start a new investigation";
});
$("#blast-task-form").addEventListener("submit", (event) => {
  event.preventDefault();
  const annotation = blastAnnotation.value.trim();
  if ((annotation.match(/\p{L}/gu) || []).length < 2) {
    $("#blast-task-feedback").textContent = "Enter a gene symbol or a short annotation from your hit.";
    return;
  }
  markPracticalTask("blast");
  $("#blast-task-feedback").textContent = "✓ Exercise completed · " + annotation;
});
