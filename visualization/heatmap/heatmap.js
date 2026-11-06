// Axes for the heatmap, and a resize helper. These replace the VizHub-only
// @ssmadha/responsive-axes package the heatmap was written against.

// Bottom (x) and left (y) axes with optional axis labels. yTickFormat ''
// hides the y tick labels (too many genes to read); null shows them.
export const axes = (
  svg,
  {
    height,
    width,
    marginBottom,
    marginLeft,
    marginRight,
    marginTop,
    xScale,
    xRotation = 0,
    yScale,
    yTickFormat = null,
    yTickSize = 6,
    xAxisLabelText = '',
    xAxisLabelOffset = 40,
    yAxisLabelText = '',
    yAxisLabelOffset = 40,
    // Also label the x axis along the top, this far above marginTop
    // (null = bottom only)
    xTopAxisOffset = null,
    // Font size of the x (tissue) tick labels, in px (d3's default is 10)
    xTickFontSize = 10,
  },
) => {
  svg
    .selectAll('g.x-axis-top')
    .data(xTopAxisOffset === null ? [] : [null])
    .join('g')
    .attr('class', 'x-axis-top')
    .attr('transform', `translate(0,${marginTop - xTopAxisOffset})`)
    .call(d3.axisTop(xScale).tickSizeOuter(0))
    .attr('font-size', xTickFontSize)
    .selectAll('.tick text')
    .attr('text-anchor', xRotation ? 'start' : 'middle')
    .attr('transform', xRotation ? `rotate(-${xRotation})` : null)
    .attr('dx', xRotation ? '0.6em' : null)
    .attr('dy', xRotation ? '0.15em' : null);

  const xAxisGroup = svg
    .selectAll('g.x-axis')
    .data([null])
    .join('g')
    .attr('class', 'x-axis')
    .attr('transform', `translate(0,${height - marginBottom})`)
    .call(d3.axisBottom(xScale).tickSizeOuter(0))
    .attr('font-size', xTickFontSize);

  xAxisGroup
    .selectAll('.tick text')
    .attr('text-anchor', xRotation ? 'end' : 'middle')
    .attr('transform', xRotation ? `rotate(-${xRotation})` : null)
    .attr('dx', xRotation ? '-0.6em' : null)
    .attr('dy', xRotation ? '0.15em' : null);

  const yAxis = d3
    .axisLeft(yScale)
    .tickSize(yTickSize)
    .tickSizeOuter(0)
    .tickFormat(yTickFormat === '' ? () => '' : yTickFormat);

  svg
    .selectAll('g.y-axis')
    .data([null])
    .join('g')
    .attr('class', 'y-axis')
    .attr('transform', `translate(${marginLeft},0)`)
    .call(yAxis);

  svg
    .selectAll('text.x-axis-label')
    .data([null])
    .join('text')
    .attr('class', 'x-axis-label')
    .attr('x', marginLeft + (width - marginLeft - marginRight) / 2)
    .attr('y', height - marginBottom + xAxisLabelOffset)
    .attr('text-anchor', 'middle')
    .text(xAxisLabelText);

  svg
    .selectAll('text.y-axis-label')
    .data([null])
    .join('text')
    .attr('class', 'y-axis-label')
    .attr(
      'transform',
      `translate(${marginLeft - yAxisLabelOffset},${
        marginTop + (height - marginTop - marginBottom) / 2
      }) rotate(-90)`,
    )
    .attr('text-anchor', 'middle')
    .text(yAxisLabelText);
};

// Keep state.dimensions.width in sync with the container's width. Returns
// the current { width }, or null until the first measurement. (Height is
// set by the heatmap itself, so height-only changes are ignored.)
export const observeResize = ({ state, setState, container }) => {
  if (!state.resizeObserver) {
    const resizeObserver = new ResizeObserver((entries) => {
      const { width } = entries[0].contentRect;
      setState((s) =>
        s.dimensions?.width === width
          ? s
          : { ...s, dimensions: { width } },
      );
    });
    resizeObserver.observe(container);
    setState((s) => ({ ...s, resizeObserver }));
  }
  return state.dimensions ?? null;
};