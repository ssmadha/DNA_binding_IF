// Table of the selected TF's targets (TFLink), next to the gene table.
// Click a heading to sort by it (again to reverse); the sort is kept when
// another TF is selected. d3 is loaded globally by tf_graph.html.

import { compareBy, headingText, nextSort } from './sortable.js';
import { geneAsifLabel } from '../asif/index.js';

// Current sort: most expressed first
let sortBy = { label: 'Expression (nTPM)', descending: true };

const formatNumber = (value, digits) =>
  value === undefined || value === null || Number.isNaN(value)
    ? ''
    : value.toFixed(digits);

export const targetTable = (
  selection,
  {
    tf, // the selected node: { id, text }
    links, // [{ source: TF ID, target: target ID, text: target symbol }]
    geneExpression, // Map gene ID -> HPA row (nTPM) in this tissue
    asifByGene, // Map gene ID -> ASIF row in this tissue (TFs only)
    shownIds, // Set of gene IDs drawn in the network graph
    onSelectGene, // called with a gene ID when an in-graph target is clicked
  },
) => {
  // One row per target (TFLink can list a pair more than once)
  const targets = new Map();
  links.forEach((link) => {
    if (link.source === tf.id && !targets.has(link.target)) {
      targets.set(link.target, link.text);
    }
  });

  const rows = [...targets].map(([id, name]) => {
    const expression = geneExpression.get(id);
    const asif = asifByGene.get(id);
    return {
      id,
      name: name || expression?.['Gene name'] || id,
      nTPM: expression ? +expression.nTPM : undefined,
      asif: asif ? asif.ASIF : undefined,
      inGraph: shownIds.has(id),
    };
  });
  // A-Z first, so rows that tie in the sorted column stay in name order
  // (the sort is stable)
  rows.sort((a, b) => a.name.localeCompare(b.name));

  selection
    .selectAll('div.target-table-caption')
    .data([null])
    .join('div')
    .attr('class', 'target-table-caption')
    .text(
      rows.length
        ? `Targets of ${tf.text} (TFLink): ${rows.length}`
        : `No TFLink targets for ${tf.text}`,
    );

  // Only the table scrolls, so the caption above it stays in view
  const scroller = selection
    .selectAll('div.target-table-scroll')
    .data([null])
    .join('div')
    .attr('class', 'target-table-scroll');

  // A new TF's list starts at the top
  if (scroller.attr('data-tf') !== tf.id) {
    scroller.attr('data-tf', tf.id).property('scrollTop', 0);
  }

  const table = scroller
    .selectAll('table.target-table')
    .data(rows.length ? [null] : [])
    .join('table')
    .attr('class', 'table table-sm target-table');

  // value: what sorting uses; text: what the cell shows
  const columns = [
    { label: 'Name', value: (d) => d.name, text: (d) => d.name },
    { label: 'ID', value: (d) => d.id, text: (d) => d.id },
    {
      label: 'Expression (nTPM)',
      value: (d) => d.nTPM,
      text: (d) => formatNumber(d.nTPM, 1),
    },
    { label: geneAsifLabel, value: (d) => d.asif, text: (d) => formatNumber(d.asif, 3) },
    {
      label: 'In network graph',
      value: (d) => (d.inGraph ? 1 : 0), // highest first = Yes first
      text: (d) => (d.inGraph ? 'Yes' : 'No'),
    },
  ];

  const draw = () => {
    const column = columns.find((c) => c.label === sortBy.label);
    const sorted = [...rows].sort(compareBy(column, sortBy.descending));

    table
      .selectAll('thead')
      .data([null])
      .join('thead')
      .selectAll('tr')
      .data([null])
      .join('tr')
      .selectAll('th')
      .data(columns)
      .join('th')
      .attr('class', 'sortable')
      .attr('title', 'Click to sort')
      .text((d) => headingText(d, sortBy))
      .on('click', (event, d) => {
        sortBy = nextSort(d, sortBy, rows);
        draw();
      });

    table
      .selectAll('tbody')
      .data([null])
      .join('tbody')
      .selectAll('tr')
      .data(sorted, (d) => d.id)
      .join('tr')
      .order()
      // Targets in the network graph: click to select them there
      .classed('in-graph', (d) => d.inGraph)
      .attr('title', (d) => (d.inGraph ? `Select ${d.name}` : null))
      .on('click', (event, d) => {
        if (d.inGraph) onSelectGene(d.id);
      })
      .selectAll('td')
      .data((row) => columns.map((c) => c.text(row)))
      .join('td')
      .text((d) => d);
  };

  draw();
};