import { bodyLegend } from './bodyLegend.js';

export const body = (
  selection,
  {
    bodyData,
    organDict,
    width,
    height,
    // Space between the organ list and the body figure (px)
    figureGap = 10,
    // Space above the body figure, below the top of the organ list (px)
    figureTopGap = 10,
    legendLabel,
    legendLabelFontSize,
    legendX,
    legendY,
    legendPadding,
    legendFontSize,
    legendColumns,
    legendColumnWidth,
    tickSpacing,
    tickPadding,
    clickedOrgan,
    setClickedOrgan,
    hoveredOrgan,
    setHoveredOrgan,
  },
) => {
  const outlineData = bodyData.filter(
    (d) => d.id === 'body',
  );

  const organData = bodyData.filter((d) => d.id !== 'body');

  // Body outline and organs share one group, scaled to fit beside the
  // organ list
  const figure = selection
    .selectAll('g.body-figure')
    .data([null])
    .join('g')
    .attr('class', 'body-figure');

  figure
    .selectAll('path.outline')
    .data(outlineData)
    .join('path')
    .attr('class', 'outline')
    .attr('fill', (d) => d.fill)
    .attr('stroke', (d) => d.stroke)
    .attr('stroke-width', (d) =>
      d.strokeWidth ? d.strokeWidth : 1,
    )
    .attr('d', (d) => d.d)
    .attr('transform', (d) =>
      d.rotate
        ? `translate(${d.x}, ${d.y}) scale(${d.scale}) rotate(${d.rotate})`
        : `translate(${d.x}, ${d.y}) scale(${d.scale})`,
    );

  figure
    .selectAll('path.organ')
    .data(organData)
    .join('path')
    .attr('class', 'organ')
    .attr('fill', (d) => d.fill)
    .attr('stroke', (d) => d.stroke)
    .attr('stroke-width', (d) =>
      d.strokeWidth ? d.strokeWidth : 1,
    )
    .attr('d', (d) => d.d)
    .attr('transform', (d) =>
      d.rotate
        ? `translate(${d.x}, ${d.y}) scale(${d.scale}) rotate(${d.rotate})`
        : `translate(${d.x}, ${d.y}) scale(${d.scale})`,
    )
    .attr('opacity', (d) =>
      clickedOrgan || hoveredOrgan
        ? d.id === organDict[clickedOrgan] ||
          d.id === organDict[hoveredOrgan]
          ? 1
          : 0.2
        : 1,
    );

  bodyLegend(selection, {
    dataDict: organDict,
    legendLabel,
    legendLabelFontSize,
    legendX,
    legendY,
    legendPadding,
    legendFontSize,
    columns: legendColumns,
    columnWidth: legendColumnWidth,
    tickSpacing,
    tickPadding,
    clickedOrgan,
    setClickedOrgan,
    hoveredOrgan,
    setHoveredOrgan,
  });

  // Fit the figure into the box right of the organ list, centered
  // sideways and top-aligned with the list (so it stays beside the list
  // when the row is made taller). getBBox() ignores an element's own
  // transform, so these are the figure's unscaled size and the legend's
  // untranslated extent.
  const legendBox = selection.select('g.legend').node().getBBox();
  const left = legendX + legendBox.x + legendBox.width + figureGap;
  const top = Math.max(legendY + legendBox.y, 0) + figureTopGap;
  const box = figure.node().getBBox();
  const pad = 5;
  const availWidth = width - left - pad;
  const availHeight = height - top - pad;
  if (box.width > 0 && availWidth > 0) {
    const scale = Math.min(
      availWidth / box.width,
      availHeight / box.height,
    );
    const x = left + (availWidth - box.width * scale) / 2 - box.x * scale;
    const y = top - box.y * scale;
    figure.attr('transform', `translate(${x},${y}) scale(${scale})`);
  }
};