const [
    asif,
    asif_melted,
    gene_cluster,
    tissue_cluster,
    ppi_edges_byGene,
    ppi_edges_string_byGene,
    hi_union,
    TFLink_Ensembl_ID,
    gene_level_expression,
] = await Promise.all([
    d3.csv("./asif/ASIF.csv"),
    d3.csv("./asif/ASIF_melted.csv"),
    d3.csv("./asif/gene_clusters.csv"),
    d3.csv("./asif/tissue_clusters.csv"),
    d3.csv("./asif/ppi_edges_byGene.csv"),
    d3.csv("./asif/ppi_edges_string_byGene.csv"),
    d3.csv("./asif/HI-union_TFonly.csv"),
    d3.csv("./asif/TFLink_Ensembl_ID.csv"),
    d3.tsv("./asif/rna_tissue_consensus.tsv"),
]);

//import * as d3 from 'd3';

//read data so that every column but the first is numeric
asif.forEach((d) => {
  Object.keys(d).forEach((key) => {
    if (key !== 'Gene ID' && key !== 'Gene Name') {
      d[key] = +d[key];
    }
  });
});

// Number, or NaN for a blank cell (+'' would give 0, i.e. "no coverage")
const numberOrNaN = (value) => (value === '' ? NaN : +value);
const COVERAGE_COLUMNS = ['DBD Domains', 'DBD Coverage', 'PPI Domains', 'PPI Coverage'];

for (const d of asif_melted) {
  d.ASIF = +d.ASIF;
  d.Expression = +d.Expression;
  // Coverage of the gene's highest-ASIF transcript in this tissue
  for (const column of COVERAGE_COLUMNS) d[column] = numberOrNaN(d[column]);
}

// Domain coverage per transcript (mean over its DNA-binding / PPI
// domains; NaN when it has none): Map transcript ID -> row
const transcript_coverage = new Map(
  (await d3.csv('./asif/transcript_coverage.csv')).map((d) => {
    for (const column of COVERAGE_COLUMNS) d[column] = numberOrNaN(d[column]);
    return [d.Transcript, d];
  }),
);

//asif_melted.sort((a, b) => {
//  return (
//    Object.keys(gene_cluster[0]).indexOf(b['Gene ID']) -
//      Object.keys(gene_cluster[0]).indexOf(a['Gene ID']) ||
//    Object.keys(tissue_cluster[0]).indexOf(a['Tissue']) -
//      Object.keys(tissue_cluster[0]).indexOf(b['Tissue'])
//  );
//});

// below is optimized version of above from ChatGPT
//
// Preprocess keys
const geneKeys = Object.keys(gene_cluster[0]);
const tissueKeys = Object.keys(tissue_cluster[0]);

// Create maps for faster lookup
const geneKeyIndexes = {};
geneKeys.forEach(
  (key, index) => (geneKeyIndexes[key] = index),
);

const tissueKeyIndexes = {};
tissueKeys.forEach(
  (key, index) => (tissueKeyIndexes[key] = index),
);

// Sort the array
asif_melted.sort((a, b) => {
  return (
    geneKeyIndexes[b['Gene ID']] -
      geneKeyIndexes[a['Gene ID']] ||
    tissueKeyIndexes[a['Tissue']] -
      tissueKeyIndexes[b['Tissue']]
  );
});

for (const key of Object.keys(gene_cluster[0])) {
  gene_cluster[0][key] = +gene_cluster[0][key];
}

for (const key of Object.keys(tissue_cluster[0])) {
  tissue_cluster[0][key] = +tissue_cluster[0][key];
}

for (const d of ppi_edges_byGene) {
  d.coverage = +d.coverage;
}

for (const d of ppi_edges_string_byGene) {
  d.coverage = +d.coverage;
}

for (const d of hi_union) {
  d.coverage = +d.coverage;
}
// Transcript-level ASIF, built with code/scripts/make_visualization_data.py
// (previously fetched from the repo-root copy on GitHub main)
const url = './asif/ASIF_transcript_melted_no0.csv';

export async function loadTranscriptData() {
  const data = await d3.csv(url);

  for (const d of data) {
    d.ASIF = +d.ASIF;
    d.Expression = +d.Expression;
    d['Percent Expression'] = +d['Percent Expression'];
  }

  return data;
}

export const main = (container) => {
  const fontSize = 20;

  //const json = JSON.stringify(transcript_data[0], null, 2);

  // container.innerHTML = `
  //   <pre style="font-size: ${fontSize}px;">${json}</pre>
  // `;
};

export {
  asif,
  asif_melted,
  gene_cluster,
  tissue_cluster,
  ppi_edges_byGene,
  ppi_edges_string_byGene,
  hi_union,
  TFLink_Ensembl_ID,
  gene_level_expression,
  transcript_coverage,
};
