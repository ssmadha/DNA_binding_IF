import { viz } from './viz.js';
import {
  asif_melted,
  gene_cluster,
  tissue_cluster,
  geneAsifLabel,
  geneAsifSelect,
  GENE_CLUSTER_COLORS,
  takeUrlState,
} from '../asif/index.js';
import { observeResize } from './heatmap.js';
import { logSlider } from '../asif/logSlider.js';

const tissueColumn = 'Tissue';
const nameColumn = 'Gene Name';
const idColumn = 'Gene ID';
const valueColumn = 'ASIF';
const expressionColumn = 'Expression';

// Expression filter (TPM). Cells below the limit are grayed out, and genes
// below it in every tissue are hidden. The slider is log-scaled (see
// asif/logSlider.js).
const DEFAULT_EXPRESSION_LIMIT = 1;
const MASK_FILL = '#d0d0d0';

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

const nTissues = new Set(asif_melted.map((d) => d[tissueColumn])).size;

// Each gene's highest expression over the tissues, for hiding genes
const geneMaxExpression = d3.rollup(
  asif_melted,
  (v) => d3.max(v, (d) => d[expressionColumn]),
  (d) => d[idColumn],
);

// Slider position <-> expression limit
const {
  steps: SLIDER_STEPS,
  positionToLimit,
  limitToPosition,
  formatLimit,
} = logSlider({ maxValue: d3.max(geneMaxExpression.values()) });

// Slider, its label and a count of the genes shown, above the heatmap
const renderControls = ({
  limit,
  nShown,
  nInView,
  yFilter,
  setState,
}) => {
  const controls = d3.select('#heatmap-controls');

  // Max or weighted-mean gene ASIF (reloads the page, keeping the
  // focused gene cluster and the expression limit)
  geneAsifSelect(controls, {
    keepState: () => ({ cluster: yFilter, limit }),
  });

  const label = controls
    .selectAll('label.expression-limit-label')
    .data([null])
    .join('label')
    .attr('class', 'form-label expression-limit-label')
    .attr('for', 'expressionLimit')
    .text(`Expression limit: ${formatLimit(limit)}`);

  controls
    .selectAll('input.expression-limit')
    .data([null])
    .join('input')
    .attr('type', 'range')
    .attr('class', 'form-range expression-limit')
    .attr('id', 'expressionLimit')
    .attr('min', 0)
    .attr('max', SLIDER_STEPS)
    .attr('step', 1)
    .property('value', limitToPosition(limit))
    // Update the label while dragging; filter (a full redraw) on release
    .on('input', (event) =>
      label.text(
        `Expression limit: ${formatLimit(
          positionToLimit(+event.target.value),
        )}`,
      ),
    )
    .on('change', (event) =>
      setState((s) => ({
        ...s,
        expressionLimit: positionToLimit(+event.target.value),
      })),
    );

  controls
    .selectAll('span.expression-summary')
    .data([null])
    .join('span')
    .attr('class', 'expression-summary')
    .text(
      `Showing ${nShown.toLocaleString()} of ${nInView.toLocaleString()} genes` +
        (yFilter === undefined ? '' : ' in this cluster') +
        '; gray cells are below the limit.',
    );

  controls
    .selectAll('button.show-all-clusters')
    .data(yFilter === undefined ? [] : [null])
    .join('button')
    .attr('type', 'button')
    .attr('class', 'btn btn-sm btn-outline-secondary show-all-clusters')
    .text('Show all clusters')
    .on('click', () =>
      setState((s) => ({ ...s, yFilter: undefined, yTickFormat: '' })),
    );
};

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
  // Genes in view (all, or the selected cluster) and those that pass the
  // expression limit in at least one tissue
  const limit = state.expressionLimit ?? DEFAULT_EXPRESSION_LIMIT;
  const genesInView = [...geneMaxExpression.keys()].filter(
    (g) =>
      state.yFilter === undefined ||
      gene_cluster[0][g] === state.yFilter,
  );
  const shownGenes = new Set(
    genesInView.filter((g) => geneMaxExpression.get(g) >= limit),
  );
  const shownData = heatmapData.filter((d) =>
    shownGenes.has(d[idColumn]),
  );

  renderControls({
    limit,
    nShown: shownGenes.size,
    nInView: genesInView.length,
    yFilter: state.yFilter,
    setState,
  });

  const nRows = shownGenes.size;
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
    data: shownData,
    // The cells are redrawn from scratch when the shown rows change
    rowsKey: `${state.yFilter}|${limit}`,
    cellShown: (d) => d[expressionColumn] >= limit,
    maskFill: MASK_FILL,
    maskLabel: 'Below limit',
    expressionValue: (d) => d[expressionColumn],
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
    // Same gene-cluster colors as the TF graph
    yAnnoColors: GENE_CLUSTER_COLORS,
    // Legend title kept short (the right margin is narrow); the Gene ASIF
    // menu and the tooltip say which gene-level ASIF this is
    legendLabel: 'ASIF',
    heatLabel: geneAsifLabel,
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

// Focused gene cluster and expression limit carried over a Gene ASIF
// switch (?cluster=N&limit=TPM)
let state = (() => {
  const { cluster, limit } = takeUrlState(['cluster', 'limit']);
  const start = {};
  const n = cluster === null ? NaN : +cluster;
  if (Object.values(gene_cluster[0]).includes(n)) {
    start.yFilter = n;
    start.yTickFormat = null;
  }
  const limitValue = limit === null ? NaN : +limit;
  if (Number.isFinite(limitValue) && limitValue >= 0) start.expressionLimit = limitValue;
  return start;
})();

const setState = (updater) => {
  const next = updater(state);
  // Nothing changed (e.g. a height-only resize): don't redraw
  if (next === state) return;
  state = next;
  main(container, { state, setState });
};

main(container, { state, setState });