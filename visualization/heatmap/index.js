import { viz } from './viz.js';
import {
  asif_melted,
  gene_cluster,
  tissue_cluster,
} from '../asif/index.js';
import { observeResize } from './heatmap.js';

const tissueColumn = 'Tissue';
const nameColumn = 'Gene Name';
const idColumn = 'Gene ID';
const valueColumn = 'ASIF';

// Row height in pixels: all genes, and one gene cluster (tall enough for
// readable gene names). The heatmap is at least as tall as the window.
const ROW_PX_ALL = 2;
const ROW_PX_CLUSTER = 12;
// Tissue label font size (px); the margins below leave room for the
// rotated labels at this size
const TISSUE_FONT_SIZE = 16;
// Top margin holds the tissue labels and the tissue-cluster strip
const MARGIN_TOP = 170;
const MARGIN_BOTTOM = 190;
const MARGIN_LEFT = 80;
const MARGIN_RIGHT = 100;
// Narrowest a tissue column may get (px) before the heatmap scrolls
// sideways instead, so the rotated tissue labels don't overlap
const MIN_COLUMN_PX = 26;

// Rows top to bottom: gene cluster 0 (highest mean ASIF) first, genes
// A-Z within a cluster (numbers by value: ZNF91 before ZNF141). The sort
// is stable, so each gene's tissues keep their cluster order.
const heatmapData = [...asif_melted].sort(
  (a, b) =>
    gene_cluster[0][a[idColumn]] - gene_cluster[0][b[idColumn]] ||
    a[nameColumn].localeCompare(b[nameColumn], undefined, {
      numeric: true,
      sensitivity: 'base',
    }),
);

// Number of genes overall and in each gene cluster, and of tissues
const nGenes = new Set(asif_melted.map((d) => d[idColumn])).size;
const nTissues = new Set(asif_melted.map((d) => d[tissueColumn])).size;
const clusterSizes = d3.rollup(
  Object.values(gene_cluster[0]),
  (v) => v.length,
  (d) => d,
);

export const main = (container, { state, setState }) => {
  const dimensions = observeResize({
    state,
    setState,
    container,
  });

  if (dimensions === null) return;

  // Fill the window, but never narrower than MIN_COLUMN_PX per tissue
  const width = Math.max(
    dimensions.width,
    MARGIN_LEFT + MARGIN_RIGHT + nTissues * MIN_COLUMN_PX,
  );
  const nRows =
    state.yFilter === undefined
      ? nGenes
      : clusterSizes.get(state.yFilter);
  const rowPx =
    state.yFilter === undefined ? ROW_PX_ALL : ROW_PX_CLUSTER;
  const height = Math.max(
    window.innerHeight - container.getBoundingClientRect().top,
    MARGIN_TOP + MARGIN_BOTTOM + nRows * rowPx,
  );

  const svg = d3
    .select(container)
    .selectAll('svg')
    .data([null])
    .join('svg')
    .attr('width', width)
    .attr('height', height);

  const vizState = {
    ...state,
    data: heatmapData,
    xLabels: (d) => d[tissueColumn],
    xRotation: 45,
    xTickFontSize: TISSUE_FONT_SIZE,
    xAxisLabelText: 'Tissue',
    xAxisLabelOffset: MARGIN_BOTTOM - 15,
    yLabels: (d) => d[nameColumn],
    yTickSize: 0,
    yAxisLabelText: '',
    yAxisLabelOffset: 17,
    heatValue: (d) => d[valueColumn],
    innerRectFill: '#E8E8E8',
    padding: 0 / 100,
    marginTop: MARGIN_TOP,
    marginBottom: MARGIN_BOTTOM,
    marginLeft: MARGIN_LEFT,
    marginRight: MARGIN_RIGHT,
    width,
    height,
    xAnnotation: tissue_cluster[0],
    xAnnoPadding: 4,
    xAnnoHeight: 10,
    yAnnotation: gene_cluster[0],
    yAnnoLabels: (d) => d[idColumn],
    yAnnoPadding: 4,
    yAnnoWidth: 10,
    legendLabel: 'ASIF',
    legendX: width - 70,
    legendY: MARGIN_TOP + 10,
    legendPadding: 20,
    legendHeight: 250,
    legendWidth: 20,
    legendTickNumber: 8,
    legendColorNumber: 100,
  };

  viz(svg, {
    state: vizState,
    setState,
  });
};

// Render loop: setState re-renders with the new state
const container = document.getElementById('viz');

let state = {};

const setState = (updater) => {
  const next = updater(state);
  // Nothing changed (e.g. a height-only resize): don't redraw
  if (next === state) return;
  state = next;
  main(container, { state, setState });
};

main(container, { state, setState });