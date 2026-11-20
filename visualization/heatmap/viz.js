import { axes } from './heatmap.js';
import { legend } from './legend.js';

export const viz = (svg, { state, setState }) => {
  const {
    data,
    xAnnotation,
    yAnnotation,
    yAnnoLabels,
    xLabels,
    xRotation,
    xTickFontSize,
    xAxisLabelText,
    xAxisLabelOffset,
    yLabels,
    yTickFormat = '',
    yTickSize,
    yAxisLabelText,
    yAxisLabelOffset,
    heatValue,
    // Name of the value in the tooltip (default: the legend label)
    heatLabel,
    marginLeft,
    marginTop,
    marginRight,
    marginBottom,
    width,
    height,
    innerRectFill,
    padding,
    xAnnoPadding,
    xAnnoHeight,
    yAnnoPadding,
    yAnnoWidth,
    // Colors of the row (gene cluster) sidebar, first cluster first
    yAnnoColors = d3.schemePaired,
    yFilter,
    legendLabel,
    legendX,
    legendY,
    legendPadding,
    legendHeight,
    legendWidth,
    legendTickNumber,
    legendColorNumber,
    // Optional expression filter: cells where cellShown(d) is false are
    // drawn in maskFill and listed in the legend as maskLabel
    cellShown,
    maskFill,
    maskLabel,
    expressionValue,
    // Changes whenever the set of shown rows changes
    rowsKey = String(yFilter),
  } = state;

  const filtData =
    yFilter !== undefined
      ? data.filter(
          (d) => yAnnotation[yAnnoLabels(d)] === yFilter,
        )
      : data;

  const xScale = d3
    .scaleBand(filtData.map(xLabels), [
      marginLeft,
      width - marginRight,
    ])
    .padding(padding);

  // Rows top to bottom in data order
  const yScale = d3.scaleBand(filtData.map(yLabels), [
    marginTop,
    height - marginBottom,
  ]);

  const heatScale = d3.scaleSequential(
    [0, d3.max(filtData, heatValue)],
    d3.interpolateInferno,
  );

  const xColor = d3.scaleOrdinal(
    Object.values(xAnnotation),
    d3.schemePaired,
  );

  const yColor = d3.scaleOrdinal(
    Object.values(yAnnotation),
    yAnnoColors,
  );

  const innerWidth = width - marginLeft - marginRight;
  const innerHeight = height - marginTop - marginBottom;

  svg
    .selectAll('rect.inner-rectangle')
    .data([null])
    .join('rect')
    .attr('class', 'inner-rectangle')
    .attr('x', marginLeft)
    .attr('y', marginTop)
    .attr('width', innerWidth)
    .attr('height', innerHeight)
    .attr('fill', innerRectFill);

  axes(svg, {
    height,
    width,
    marginBottom,
    marginLeft,
    marginRight,
    marginTop,
    xScale,
    xRotation,
    yScale,
    yTickFormat,
    yTickSize,
    xAxisLabelText,
    xAxisLabelOffset,
    yAxisLabelText,
    yAxisLabelOffset,
    // Tissue names along the top too, just above the tissue-cluster strip
    xTopAxisOffset: xAnnoPadding + xAnnoHeight + 2,
    xTickFontSize,
  });

  // One tooltip div, reused across re-renders
  const hmToolTip = d3
    .select('body')
    .selectAll('div.heatmap-tooltip')
    .data([null])
    .join((enter) => enter.append('div').style('opacity', 0))
    .attr('class', 'heatmap-tooltip');

  // Heatmap cells live in their own group. When the shown rows change
  // (cluster or expression filter), the group is emptied in one step and
  // the cells are drawn fresh: letting d3 remove tens of thousands of
  // leftover cells one by one takes Firefox 10-40 s.
  const cellsGroup = svg
    .selectAll('g.cells')
    .data([null])
    .join('g')
    .attr('class', 'cells');
  if (cellsGroup.attr('data-rows') !== rowsKey) {
    cellsGroup.node().replaceChildren();
    cellsGroup.attr('data-rows', rowsKey);
  }

  cellsGroup
    .selectAll('rect.mark')
    .data(filtData)
    .join('rect')
    .attr('class', 'mark')
    .attr('x', (d) => xScale(xLabels(d)))
    .attr('y', (d) => yScale(yLabels(d)))
    .attr('width', xScale.bandwidth())
    .attr('height', yScale.bandwidth())
    .attr('fill', (d) =>
      cellShown && !cellShown(d) ? maskFill : heatScale(heatValue(d)),
    )
    .on('mouseover', function (event, d) {
      const [pointerX, pointerY] = d3.pointer(event);
      hmToolTip
        .transition()
        .duration(200)
        .style('opacity', 0.9);
      hmToolTip
        .html(
          `Gene: ${yLabels(d)} <br>
        Tissue: ${xLabels(d)} <br>
        ${heatLabel ?? legendLabel}: ${heatValue(d).toFixed(3)}` +
            (expressionValue
              ? `<br>Expression: ${d3.format(',.2f')(expressionValue(d))} TPM` +
                (cellShown && !cellShown(d) ? ' (below limit)' : '')
              : ''),
        )
        .style('position', 'fixed')
        // position: fixed, so viewport (client) coordinates
        .style('left', event.clientX + 10 + 'px')
        .style('top', event.clientY + 10 + 'px')
        .style('background', '#bbbbbb');
    })
    .on('mouseout', function () {
      hmToolTip
        .transition()
        .duration(500)
        .style('opacity', 0);
      hmToolTip.html('');
    });

  //remove duplicates from the xLabels column of filtData
  const xAnnotationDedup = Array.from(
    new Set(filtData.map(xLabels)),
  );

  //X annotation
  svg
    .selectAll('rect.xAnnotation')
    .data(xAnnotationDedup)
    .join('rect')
    .attr('class', 'xAnnotation')
    .attr('x', (d) => xScale(d))
    .attr('y', marginTop - xAnnoPadding - xAnnoHeight)
    .attr('width', xScale.bandwidth())
    .attr('height', xAnnoHeight)
    .attr('fill', (d) => xColor(xAnnotation[d]));

  // One [yLabel, yAnnoLabel] pair per gene (a Set of arrays doesn't
  // dedupe, since every array is a new object)
  const yAnnotationDedup = Array.from(
    new Map(
      filtData.map((d) => [yLabels(d), [yLabels(d), yAnnoLabels(d)]]),
    ).values(),
  );

  //Y annotation
  svg
    .selectAll('rect.yAnnotation')
    .data(yAnnotationDedup)
    .join('rect')
    .attr('class', 'yAnnotation')
    .attr('x', width - marginRight + yAnnoPadding)
    .attr('y', (d) => yScale(d[0]))
    .attr('width', yAnnoWidth)
    .attr('height', yScale.bandwidth())
    .attr('fill', (d) => yColor(yAnnotation[d[1]]))
    .style('cursor', 'pointer')
    .on('click', (event, d) => {
      setState((state) => ({
        ...state,
        yFilter:
          yFilter === undefined
            ? yAnnotation[d[1]]
            : undefined,
        yTickFormat: yFilter === undefined ? null : '',
      }));
    });

  legend(svg, {
    colorScale: heatScale,
    legendLabel,
    legendX,
    legendY,
    legendPadding,
    legendHeight,
    legendWidth,
    legendTickNumber,
    legendColorNumber,
    maskFill: cellShown ? maskFill : undefined,
    maskLabel,
  });
};
