// Left table under the graph: the selected gene's row, then its
// transcripts in this tissue. The gene row and the transcript headings
// stay put; only the transcript rows scroll. Click a transcript heading to
// sort by it (again to reverse). d3 is loaded globally by tf_graph.html.

import { compareBy, headingText, nextSort } from './sortable.js';
import { geneAsifLabel } from '../asif/index.js';

// Mean domain coverage and the number of domains, e.g. "0.94 (2)";
// "none" when the transcript has no domains of that type
const formatCoverage = (coverage, nDomains) =>
  !nDomains || Number.isNaN(coverage)
    ? 'none'
    : `${coverage.toFixed(2)} (${nDomains})`;

const coverageNote =
  'Mean coverage of the DNA-binding (DBD) / PPI domains; number of ' +
  'domains in brackets. Gene row: its highest-ASIF transcript in this ' +
  'tissue (starred below).';

const geneColumns = [
  { label: 'Name', text: (d) => d['Gene Name'] },
  { label: 'ID', text: (d) => d['Gene ID'] },
  { label: geneAsifLabel, text: (d) => d.ASIF.toFixed(3) },
  { label: 'Expression', text: (d) => d.Expression.toFixed(2) },
  {
    label: 'DBD coverage',
    text: (d) => formatCoverage(d['DBD Coverage'], d['DBD Domains']),
  },
  {
    label: 'PPI coverage',
    text: (d) => formatCoverage(d['PPI Coverage'], d['PPI Domains']),
  },
];

// value: what sorting uses (NaN sorts last either way)
const transcriptColumns = [
  {
    label: 'ID',
    value: (d) => d.Transcript,
    // Star: the highest-ASIF transcript, whose coverage the gene row shows
    text: (d) => d.Transcript + (d.isTop ? ' ★' : ''),
  },
  { label: 'ASIF', value: (d) => d.ASIF, text: (d) => d.ASIF.toFixed(3) },
  {
    label: 'Expression',
    value: (d) => d.Expression,
    text: (d) => d.Expression.toFixed(2),
  },
  {
    label: 'Percent Expression',
    value: (d) => d['Percent Expression'],
    text: (d) => (d['Percent Expression'] * 100).toFixed(2) + '%',
  },
  {
    label: 'DBD coverage',
    value: (d) => d.coverage['DBD Coverage'] ?? NaN,
    text: (d) =>
      formatCoverage(d.coverage['DBD Coverage'], d.coverage['DBD Domains']),
  },
  {
    label: 'PPI coverage',
    value: (d) => d.coverage['PPI Coverage'] ?? NaN,
    text: (d) =>
      formatCoverage(d.coverage['PPI Coverage'], d.coverage['PPI Domains']),
  },
];

// Current sort; kept when another gene is selected
let sortBy = { label: 'Expression', descending: true };

export const infoView = (
  selection,
  { nodes, data, subData, tissue, coverage },
) => {
  // Rebuild only when the selected gene(s) or tissue change, not on every
  // render (zooming redraws many times a second; the filters below scan
  // the whole ASIF and transcript tables)
  const key = `${tissue}|${(nodes ?? []).map((d) => d.id).join(',')}`;
  if (selection.attr('data-key') === key) return;
  selection.attr('data-key', key);

  const ids = new Set((nodes ?? []).map((d) => d.id));
  const geneRows = data.filter(
    (d) => ids.has(d['Gene ID']) && d.Tissue === tissue,
  );
  const gene = geneRows[0];

  // Gene table: headings + one row, fixed
  const geneTable = selection
    .selectAll('table.info-view')
    .data([null])
    .join('table')
    .attr('class', 'table info-view');

  geneTable
    .selectAll('thead')
    .data([null])
    .join('thead')
    .selectAll('tr')
    .data([null])
    .join('tr')
    .selectAll('th')
    .data(geneColumns)
    .join('th')
    .text((d) => d.label)
    .attr('title', (d) =>
      d.label.endsWith('coverage') ? coverageNote : null,
    );

  geneTable
    .selectAll('tbody')
    .data([null])
    .join('tbody')
    .attr('class', 'table-group-divider')
    .selectAll('tr')
    .data(geneRows)
    .join('tr')
    .attr('class', 'gene')
    .selectAll('td')
    .data((row) => geneColumns.map((c) => c.text(row)))
    .join('td')
    .text((d) => d);

  // Transcripts of the gene in this tissue
  const transcripts = gene
    ? subData
        .filter(
          (d) => d.Tissue === tissue && d.Gene === gene['Gene ID'],
        )
        .map((d) => ({
          ...d,
          isTop: d.Transcript === gene['Top Transcript'],
          coverage: coverage.get(d.Transcript) ?? {},
        }))
    : [];

  // Only this box scrolls; its headings stick to its top
  const scroller = selection
    .selectAll('div.transcript-scroll')
    .data([null])
    .join('div')
    .attr('class', 'transcript-scroll')
    .property('scrollTop', 0);

  const transcriptTable = scroller
    .selectAll('table.transcript')
    .data(transcripts.length ? [null] : [])
    .join('table')
    .attr('class', 'transcript table');

  const renderTranscripts = () => {
    const column = transcriptColumns.find((c) => c.label === sortBy.label);
    const rows = [...transcripts].sort(compareBy(column, sortBy.descending));

    transcriptTable
      .selectAll('thead')
      .data([null])
      .join('thead')
      .selectAll('tr')
      .data([null])
      .join('tr')
      .selectAll('th')
      .data(transcriptColumns)
      .join('th')
      .attr('class', 'sortable')
      .attr('title', (d) =>
        d.label.endsWith('coverage')
          ? `${coverageNote} Click to sort.`
          : 'Click to sort',
      )
      .text((d) => headingText(d, sortBy))
      .on('click', (event, d) => {
        sortBy = nextSort(d, sortBy, transcripts);
        renderTranscripts();
      });

    transcriptTable
      .selectAll('tbody')
      .data([null])
      .join('tbody')
      .attr('class', 'table-divider')
      .selectAll('tr')
      .data(rows, (d) => d.Transcript)
      .join('tr')
      .order()
      .selectAll('td')
      .data((row) => transcriptColumns.map((c) => c.text(row)))
      .join('td')
      .text((d) => d);
  };

  renderTranscripts();
};