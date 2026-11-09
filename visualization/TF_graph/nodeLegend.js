//import * as d3 from 'd3';

// based on https://vizhub.com/curran/a446f43c024a49608f7ae418cde946a2?file=colorLegend.js
export const nodeLegend = (
  selection,
  {
    colorScale,
    colorLabel,
    sizeScale,
    sizeLabel,
    legendLabelFontSize,
    legendX,
    legendY,
    legendFontSize,
    legendPadding,
    colorPadding,
    colorHeight,
    colorWidth,
    colorTickNumber,
    colorNumber,
    legendSpacing,
    sizeNumber,
    sizeSpacing, // gap between the edges of neighboring sizes
    sizeLabelSpacing = 18, // minimum distance between their labels
    sizePadding, // gap between the sizes and their labels
    sizeLabelWidth = 30, // room kept for the widest label ("1000")
    // Zoomed in, genes are squares of the circle's area: show squares
    squares = false,
    // Current zoom: the sizes are drawn as large as the genes on screen
    zoom = 1,
  },
) => {
  const colorGroup = selection
    .selectAll('g.color-legend')
    .data([null])
    .join('g')
    .attr('class', 'color-legend')
    .attr('transform', `translate(${legendX},${legendY})`);

  colorGroup
    .selectAll('text.label')
    .data([null])
    .join('text')
    .attr('class', 'label')
    .attr('font-size', legendLabelFontSize)
    .text(colorLabel);

  const colorTicks = colorScale.ticks(colorTickNumber);

  colorGroup
    .selectAll('text.ticks')
    .data(colorTicks)
    .join('text')
    .attr('class', 'ticks')
    .text((d) => d)
    .attr('x', colorWidth + 5)
    .attr(
      'y',
      (d, i) =>
        legendPadding +
        (i * colorHeight) / colorTicks.length,
    )
    .attr('dy', '0.32em')
    .attr('font-size', legendFontSize);
  //.attr('dominant-baseline', 'central')
  //.attr('text-alignment', 'begin');

  const legendColorVals = colorScale.ticks(colorNumber);

  colorGroup
    .selectAll('rect.heat')
    .data(legendColorVals)
    .join('rect')
    .attr('class', 'heat')
    .attr('x', 0)
    .attr(
      'y',
      (d, i) =>
        colorPadding +
        ((i - 0.5) * colorHeight) / legendColorVals.length,
    )
    .attr('height', colorHeight / legendColorVals.length)
    .attr('width', colorWidth)
    .attr('fill', (d) => colorScale(d));

  const sizeGroup = selection
    .selectAll('g.size-legend')
    .data([null])
    .join('g')
    .attr('class', 'size-legend')
    .attr(
      'transform',
      `translate(${legendX},${legendY + colorHeight + legendSpacing})`,
    );

  sizeGroup
    .selectAll('text.size-label')
    .data([null])
    .join('text')
    .attr('class', 'size-label')
    .attr('font-size', legendLabelFontSize)
    .text(sizeLabel);

  // Log scale: one tick per power of 10 in the domain (at most sizeNumber,
  // the largest ones); d3's log ticks would list 1, 2, 3, ... 9 too. A
  // power just under the lowest value (e.g. 1 when the lowest is 1.02) is
  // kept; it gets the smallest size, like those values.
  const [lo, hi] = sizeScale.domain();
  const allTicks = d3
    .range(Math.ceil(Math.log10(lo / 1.5)), Math.floor(Math.log10(hi)) + 1)
    .map((p) => +(10 ** p).toPrecision(1));

  // Sizes as drawn on screen at the current zoom
  const radius = (d) => sizeScale(d) * zoom;

  // Each size below the last with a sizeSpacing gap between their edges
  // (but labels at least sizeLabelSpacing apart). The first one sits far
  // enough below the "Expression" heading (baseline at 0, plus room for
  // its descenders) that a large one doesn't overlap it.
  const headingGap = 12;
  const positions = (ticks) =>
    ticks.reduce((ys, tick, i) => {
      ys.push(
        i === 0
          ? Math.max(legendPadding, headingGap + radius(tick))
          : ys[i - 1] +
              Math.max(
                sizeLabelSpacing,
                radius(ticks[i - 1]) + radius(tick) + sizeSpacing,
              ),
      );
      return ys;
    }, []);

  // Keep the sizes that fit: no wider than the column leaves room for
  // (beside the labels), at most sizeNumber of the largest, and dropping
  // the largest until the list fits the height. Always at least the
  // smallest, even zoomed in so far that it doesn't fit.
  const sizeTop = legendY + colorHeight + legendSpacing;
  const maxRadius =
    (+selection.attr('width') - legendX - sizePadding - sizeLabelWidth) / 2;
  let sizeTicks = allTicks
    .filter((d) => radius(d) <= maxRadius)
    .slice(-sizeNumber);
  const fitsHeight = (ticks) => {
    const ys = positions(ticks);
    const last = ticks.length - 1;
    return sizeTop + ys[last] + radius(ticks[last]) <= +selection.attr('height');
  };
  while (sizeTicks.length > 1 && !fitsHeight(sizeTicks)) {
    sizeTicks = sizeTicks.slice(0, -1);
  }
  if (!sizeTicks.length) sizeTicks = allTicks.slice(0, 1);
  const sizeY = positions(sizeTicks);

  // One column, centered on the widest size shown; labels to its right
  const columnRadius = d3.max(sizeTicks, radius) ?? 0;

  sizeGroup
    .selectAll('g.size-ticks')
    .data(sizeTicks)
    .join((enter) =>
      enter
        .append('g')
        .attr('class', 'tick')
        .call((selection) => {
          selection.append('text');
        }),
    )
    .attr('class', 'size-ticks')
    .attr('transform', (d, i) => `translate(${columnRadius}, ${sizeY[i]})`)
    .call((selection) => {
      selection
        .selectAll('circle')
        .data((d) => (squares ? [] : [d]))
        .join('circle')
        .attr('cx', 0)
        .attr('cy', 0)
        .attr('r', radius);

      // same area as the circle: side r * sqrt(pi), centered
      const half = (d) => (radius(d) * Math.sqrt(Math.PI)) / 2;
      selection
        .selectAll('rect')
        .data((d) => (squares ? [d] : []))
        .join('rect')
        .attr('x', (d) => -half(d))
        .attr('y', (d) => -half(d))
        .attr('width', (d) => 2 * half(d))
        .attr('height', (d) => 2 * half(d));

      selection
        .select('text')
        .text(d3.format('~g'))
        .attr('x', columnRadius + sizePadding)
        .attr('y', 0)
        .attr('dominant-baseline', 'middle')
        .attr('font-size', legendFontSize);
    });
};
