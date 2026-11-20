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

// Gene cluster colors, cluster 0 first (TF graph node outlines and the
// heatmap's gene-cluster sidebar)
export const GENE_CLUSTER_COLORS = [
  'red', 'orange', 'pink', 'green', 'blue', 'indigo',
  'violet', 'grey', 'black', 'cyan', 'magenta', 'forestgreen',
];

// Gene-level ASIF shown on the pages: the highest transcript ASIF (max) or
// the expression-weighted mean impact factor (see
// code/scripts/make_visualization_data.py). Picked with ?asif=wmean in the
// URL, else the last choice in this browser, else max. The pages read d.ASIF,
// which holds the chosen value; changing it reloads the page. The clusters
// are always the ones computed from the max.
export const GENE_ASIF_METHODS = {
  max: { label: 'Max', column: 'ASIF Max', axisLabel: 'ASIF (max)' },
  wmean: {
    label: 'Weighted mean',
    column: 'ASIF Weighted Mean',
    axisLabel: 'ASIF (weighted mean)',
  },
};
const GENE_ASIF_KEY = 'geneAsifMethod';

const pickGeneAsifMethod = () => {
  const fromUrl = new URLSearchParams(window.location.search).get('asif');
  if (fromUrl in GENE_ASIF_METHODS) {
    // Remember it, so the other page shows the same one
    try {
      localStorage.setItem(GENE_ASIF_KEY, fromUrl);
    } catch {}
    return fromUrl;
  }
  try {
    const saved = localStorage.getItem(GENE_ASIF_KEY);
    if (saved in GENE_ASIF_METHODS) return saved;
  } catch {}
  return 'max';
};
export const geneAsifMethod = pickGeneAsifMethod();
export const geneAsifLabel = GENE_ASIF_METHODS[geneAsifMethod].axisLabel;

// Reload the page showing another gene-level ASIF (remembered in this
// browser, and kept in the URL so links to the page keep it). keep: view
// state to carry over the reload as URL parameters ({name: value}; null or
// undefined leaves it out), read back with takeUrlState.
const setGeneAsifMethod = (method, keep = {}) => {
  try {
    localStorage.setItem(GENE_ASIF_KEY, method);
  } catch {}
  const url = new URL(window.location.href);
  url.searchParams.set('asif', method);
  for (const [name, value] of Object.entries(keep)) {
    if (value === null || value === undefined) url.searchParams.delete(name);
    else url.searchParams.set(name, value);
  }
  window.location.href = url.toString();
};

// Read view-state URL parameters ({name: string or null}) and drop them
// from the address bar, so they only apply once (a later refresh doesn't
// bring back a focus the user has since cleared)
export const takeUrlState = (names) => {
  const url = new URL(window.location.href);
  const values = Object.fromEntries(
    names.map((name) => [name, url.searchParams.get(name)]),
  );
  if (names.some((name) => url.searchParams.has(name))) {
    names.forEach((name) => url.searchParams.delete(name));
    window.history.replaceState(null, '', url.toString());
  }
  return values;
};

// "Gene ASIF: [Max | Weighted mean]" drop-down, joined into a d3 selection.
// keepState() returns the view state to carry over the reload (see
// setGeneAsifMethod).
export const geneAsifSelect = (selection, { keepState = () => ({}) } = {}) => {
  const div = selection
    .selectAll('div.gene-asif-select')
    .data([null])
    .join('div')
    .attr('class', 'gene-asif-select')
    .attr(
      'title',
      'Max: the highest transcript ASIF. Weighted mean: the mean impact ' +
        "factor of the gene's transcripts, weighted by their expression. " +
        'Clusters are computed from the max either way.',
    );
  div
    .selectAll('label')
    .data([null])
    .join('label')
    .attr('for', 'geneAsifMethod')
    .text('Gene ASIF:');
  div
    .selectAll('select')
    .data([null])
    .join('select')
    .attr('id', 'geneAsifMethod')
    .attr('class', 'form-select form-select-sm')
    .on('change', (event) => setGeneAsifMethod(event.target.value, keepState()))
    .selectAll('option')
    .data(Object.entries(GENE_ASIF_METHODS))
    .join('option')
    .attr('value', ([key]) => key)
    .property('selected', ([key]) => key === geneAsifMethod)
    .text(([, { label }]) => label);
};

// CSV columns: ASIF = max, ASIF Weighted Mean
for (const d of asif_melted) {
  d['ASIF Max'] = +d.ASIF;
  d['ASIF Weighted Mean'] = +d['ASIF Weighted Mean'];
  d.ASIF = d[GENE_ASIF_METHODS[geneAsifMethod].column];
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
