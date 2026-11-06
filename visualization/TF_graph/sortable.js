// Click-to-sort helpers shared by the tables under the TF graph.
// A column: { label, value: row -> number | string, ... }.
// A sort: { label, descending }.

const isMissing = (v) => v === undefined || v === null || Number.isNaN(v);

// Comparator for a column; missing values (NaN, undefined) always last
export const compareBy = (column, descending) => (a, b) => {
  const x = column.value(a);
  const y = column.value(b);
  if (isMissing(x) || isMissing(y)) return isMissing(x) - isMissing(y);
  const order = typeof x === 'string' ? x.localeCompare(y) : x - y;
  return descending ? -order : order;
};

// Sort after clicking a heading: the same column flips direction; a new
// column starts A-Z for text, highest first for numbers
export const nextSort = (column, sort, rows) =>
  column.label === sort.label
    ? { label: column.label, descending: !sort.descending }
    : {
        label: column.label,
        descending: rows.length === 0 || typeof column.value(rows[0]) !== 'string',
      };

// Heading text with an arrow on the sorted column (non-breaking space
// keeps the arrow on the word)
export const headingText = (column, sort) =>
  column.label +
  (column.label === sort.label ? (sort.descending ? ' ▼' : ' ▲') : '');