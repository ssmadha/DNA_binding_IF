//import * as d3 from 'd3';

// Star with points up, right, down and left, centered on 0,0: outer radius
// at the points, inner radius between them
const fourPointStar = (outer, inner) => {
  const points = d3.range(8).map((i) => {
    const angle = (i * Math.PI) / 4 - Math.PI / 2;
    const radius = i % 2 ? inner : outer;
    return [radius * Math.cos(angle), radius * Math.sin(angle)];
  });
  return `M${points.join('L')}Z`;
};

export const graph = (
  selection,
  {
    nodes,
    links,
    packData,
    nodeStrokeWidth = 1,
    linkStrokeWidth = 1,
    textFontSize = 4,
    transform,
    zoomNameLimit,
    hoveredCluster,
    clickedCluster,
    setClickedNode,
    setState,
    selectedIds = [], // IDs of the clicked node(s), marked with a star
    linkOpacity = () => 1, // node -> opacity of the line ends at that node
    searchIds = null, // gene search matches (Set of IDs); others are faded
  },
) => {
  // Gene search fading: non-matching genes and their lines fade back;
  // a line from a match to a non-match stays half visible
  const SEARCH_FADE = 0.12;
  const searchFaded = (d) => searchIds !== null && !searchIds.has(d.id);
  const searchLinkFactor = (d) =>
    [1, 0.35, SEARCH_FADE][searchFaded(d.source) + searchFaded(d.target)];

  // Zoomed-in squares have the same area as the circle: side r * sqrt(pi)
  const halfSide = (d) => (d.r * Math.sqrt(Math.PI)) / 2;

  // Drag moves the node object itself, which the links share, so lines
  // and later layouts follow it (copying it, as before, left the links and
  // the layout on the old copy). The node is kept fully inside the
  // visible part of the graph, so it can't be dropped off-screen.
  const dragBehavior = d3
    .drag()
    .on('drag', (event, d) => {
      const t = d3.zoomTransform(selection.node());
      const clamp = (v, lo, hi) => Math.max(lo, Math.min(hi, v));
      d.x = clamp(
        event.x,
        t.invertX(0) + d.r,
        t.invertX(+selection.attr('width')) - d.r,
      );
      d.y = clamp(
        event.y,
        t.invertY(0) + d.r,
        t.invertY(+selection.attr('height')) - d.r,
      );
      setState((state) => ({ ...state, keepData: true, freezeSim: true }));
    });

  let hmToolTip = d3.select('body .tooltip');

  if (hmToolTip.empty()) {
    hmToolTip = d3
      .select('body')
      .append('div')
      .attr('class', 'tooltip')
      .style('opacity', 0);
  }

  selection
    .selectAll('rect.background')
    .data([null])
    .join('rect')
    .attr('class', 'background')
    .attr('width', '100%')
    .attr('height', '100%')
    .attr('fill', '#FFFFFF')
    // Clicking the background clears the selected gene (a pan doesn't
    // count: d3.zoom swallows the click that ends a drag)
    .on('click', () => setClickedNode(null));

  const networkGroup = selection
    .selectAll('g.networkGraph')
    .data([null])
    .join('g')
    .attr('class', 'networkGraph')
    .attr('transform', transform);

  // Bottom layers, created first so everything else (nodes, labels,
  // added later as they come into view) is drawn on top: the selected
  // node's star, then the links
  const [starLayer, linkLayer] = ['star-layer', 'link-layer'].map((name) =>
    networkGroup
      .selectAll(`:scope > g.${name}`)
      .data([null])
      .join('g')
      .attr('class', name),
  );

  // if we don't have any nodes
  if (!nodes || nodes.length < 1) {
    // Remove the whole node groups (not just their circles): empty groups
    // left behind would be reused, circle-less, when an organ is picked again
    networkGroup.selectAll('g.nodeGroup').remove();
    networkGroup.selectAll('text.nodes').remove();
    networkGroup.selectAll('path.selected-star').remove();
    networkGroup.selectAll('defs.link-gradients').remove();

    networkGroup.selectAll('path.links').remove();
    return;
  }

  // Draw only the nodes in view with the current transform: any part of
  // the node (or its selection star, which reaches 12 px past it) inside
  // the SVG, not just its center, so nodes don't vanish half-visible
  const currentTransform = d3.zoomTransform(selection.node());
  const viewWidth = +selection.attr('width');
  const viewHeight = +selection.attr('height');
  const viewableNodes = nodes.filter((node) => {
    const [x, y] = currentTransform.apply([node.x, node.y]);
    const reach = (node.r + 12) * currentTransform.k;
    return (
      x + reach >= 0 &&
      x - reach <= viewWidth &&
      y + reach >= 0 &&
      y - reach <= viewHeight
    );
  });

  // Zoomed out: each gene is a circle colored by its ASIF. Zoomed in: a
  // gray square of the same area holding a treemap of its transcripts
  // (tile area = expression, color = transcript ASIF).
  const zoomedIn = !!transform && transform.k > zoomNameLimit;
  const clusterOpacity = (d) =>
    (hoveredCluster !== null && hoveredCluster !== undefined) ||
    (clickedCluster !== null && clickedCluster !== undefined)
      ? d.cluster === hoveredCluster || d.cluster === clickedCluster
        ? 1
        : 0.2
      : 1;

  // Treemap tiles of a gene's square, relative to its top-left corner,
  // inside the square's border
  const treemapTiles = (node) => {
    const root = packData[node.id];
    if (!root || !root.children) return [];
    const inner = Math.max(halfSide(node) * 2 - nodeStrokeWidth, 0);
    d3.treemap().size([inner, inner]).round(false)(root);
    // zero-expression transcripts get no area (their 1 px outline would
    // still show as a dot)
    return root.leaves().filter((tile) => tile.x1 > tile.x0 && tile.y1 > tile.y0);
  };

  const nodeGroups = networkGroup
    .selectAll('g.nodeGroup')
    .data(viewableNodes, (d) => d.id)
    .join((enter) => enter.append('g').attr('class', 'nodeGroup'))
    .attr('stroke-width', nodeStrokeWidth)
    // Cluster highlight x gene search fade
    .attr('opacity', (d) => {
      const opacity = clusterOpacity(d) * (searchFaded(d) ? SEARCH_FADE : 1);
      return opacity === 1 ? null : opacity;
    })
    .style('cursor', 'pointer')
    // Drag nodes at every zoom level. A drag doesn't count as a click, so
    // it doesn't select the node.
    .call(dragBehavior)
    .on('click', (event, d) => setClickedNode(d))
    .on('mouseover', function (event, d) {
      hmToolTip.transition().duration(300).style('opacity', 0.9);
      hmToolTip
        .html(`ID: ${d.id} <br>Name: ${d.text}`)
        .style('position', 'fixed')
        .style('left', event.pageX + 10 + 'px')
        .style('top', event.pageY + 10 + 'px')
        .style('background', '#DDDDDD');
    })
    .on('mouseout', function () {
      hmToolTip.transition().duration(500).style('opacity', 0);
      hmToolTip.html('');
    });

  nodeGroups
    .selectAll('circle.nodes')
    .data((d) => (zoomedIn ? [] : [d]))
    .join('circle')
    .attr('class', 'nodes')
    .attr('cx', (d) => d.x)
    .attr('cy', (d) => d.y)
    .attr('r', (d) => d.r)
    .attr('fill', (d) => d.fill)
    .attr('stroke', (d) => d.stroke);

  // The square first, so its tiles are drawn on top of it
  nodeGroups
    .selectAll('rect.nodes')
    .data((d) => (zoomedIn ? [d] : []))
    .join('rect')
    .attr('class', 'nodes')
    .attr('x', (d) => d.x - halfSide(d))
    .attr('y', (d) => d.y - halfSide(d))
    .attr('width', (d) => halfSide(d) * 2)
    .attr('height', (d) => halfSide(d) * 2)
    .attr('fill', '#777777')
    .attr('stroke', (d) => d.stroke);

  nodeGroups
    .selectAll('rect.descendants')
    .data(
      (d) =>
        zoomedIn
          ? treemapTiles(d).map((tile) => ({
              x: d.x - halfSide(d) + nodeStrokeWidth / 2 + tile.x0,
              y: d.y - halfSide(d) + nodeStrokeWidth / 2 + tile.y0,
              width: tile.x1 - tile.x0,
              height: tile.y1 - tile.y0,
              fill: tile.data.fill,
              id: tile.data.Transcript,
            }))
          : [],
      (tile) => tile.id,
    )
    .join('rect')
    .attr('class', 'descendants')
    .attr('x', (tile) => tile.x)
    .attr('y', (tile) => tile.y)
    .attr('width', (tile) => tile.width)
    .attr('height', (tile) => tile.height)
    .attr('fill', (tile) => tile.fill)
    // thin white lines between tiles, 1 px at any zoom
    .attr('stroke', '#ffffff')
    .attr('stroke-width', 1)
    .attr('vector-effect', 'non-scaling-stroke');

  // Four-point star behind the selected node: in the bottom layer so the
  // node and links sit on top and only the star's points show
  starLayer
    .selectAll('path.selected-star')
    .data(
      nodes.filter((d) => selectedIds.includes(d.id)),
      (d) => d.id,
    )
    .join((enter) =>
      enter
        .append('path')
        .attr('class', 'selected-star'),
    )
    .attr('d', (d) => fourPointStar(d.r + 12, d.r * 0.6))
    .attr('transform', (d) => `translate(${d.x},${d.y})`)
    .attr('fill', '#ffc107')
    .attr('stroke', '#7a5c00')
    .attr('stroke-width', 1)
    .attr('pointer-events', 'none');

  // Define the arrowhead marker
  networkGroup
    .selectAll('marker.arrowhead')
    .data([null])
    .join('marker')
    .attr('id', 'arrowhead')
    .attr('class', 'arrowhead')
    .attr('markerWidth', 10)
    .attr('markerHeight', 10)
    .attr('refX', 9)
    .attr('refY', 5)
    .attr('orient', 'auto-start-reverse')
    .selectAll('path')
    .data([null])
    .join('path')
    .attr('d', 'M0,1 L0,9 L10,5 z')
    .attr('fill', 'context-stroke'); // Path for arrowhead shape

  // Distance from a node's center to its edge in a direction: the circle's
  // radius, or (zoomed in) where the line leaves the square
  const edgeDistance = (node, angle) =>
    zoomedIn
      ? halfSide(node) /
        Math.max(Math.abs(Math.cos(angle)), Math.abs(Math.sin(angle)))
      : node.r;

  // Where a line meets each node's edge (thank ChatGPT for the line ends code)
  const lineEnds = (d) => {
    const angle = Math.atan2(
      d.target.y - d.source.y,
      d.target.x - d.source.x,
    );
    const sourceReach = edgeDistance(d.source, angle) + 1;
    const targetReach = edgeDistance(d.target, angle) + 1;
    return {
      source: {
        x: d.source.x + sourceReach * Math.cos(angle),
        y: d.source.y + sourceReach * Math.sin(angle),
      },
      target: {
        x: d.target.x - targetReach * Math.cos(angle),
        y: d.target.y - targetReach * Math.sin(angle),
      },
    };
  };
  const isLoop = (d) => d.source.id === d.target.id;
  const linkKey = (d) => `${d.source.id}-${d.target.id}`;

  // Each line fades from one end's opacity to the other's (linkOpacity,
  // from each gene's PPI coverage), via its own gradient along the line
  const gradients = networkGroup
    .selectAll('defs.link-gradients')
    .data([null])
    .join('defs')
    .attr('class', 'link-gradients')
    .selectAll('linearGradient')
    .data(links.filter((d) => !isLoop(d)), linkKey)
    .join((enter) =>
      enter
        .append('linearGradient')
        .attr('gradientUnits', 'userSpaceOnUse')
        .call((g) => g.append('stop').attr('offset', 0))
        .call((g) => g.append('stop').attr('offset', 1)),
    )
    .attr('id', (d) => `link-gradient-${linkKey(d)}`)
    .each(function (d) {
      const ends = lineEnds(d);
      d3.select(this)
        .attr('x1', ends.source.x)
        .attr('y1', ends.source.y)
        .attr('x2', ends.target.x)
        .attr('y2', ends.target.y);
    });
  gradients
    .selectAll('stop')
    .data((d) => [
      [d.color, linkOpacity(d.source)],
      [d.color, linkOpacity(d.target)],
    ])
    .attr('stop-color', (d) => d[0])
    .attr('stop-opacity', (d) => d[1]);

  linkLayer
    .selectAll('path.links')
    .data(links)
    .join('path')
    .attr('class', 'links')
    .attr('d', (d) => {
      if (!isLoop(d)) {
        const { source, target } = lineEnds(d);
        return `M${source.x},${source.y} ${target.x},${target.y}`; // straight path
      } else {
        // Loop off the node's right edge
        const x = d.source.x + edgeDistance(d.source, 0);
        return `M${x},${d.source.y}
                Q${x + 15},${d.source.y + 11} ,
                ${x + 15},${d.source.y - 3}T
                ${x},${d.source.y}`;
      }
    })
    .attr('fill', 'none')
    .attr('stroke', (d) =>
      isLoop(d) ? d.color : `url(#link-gradient-${linkKey(d)})`,
    )
    // Self-loops: one gene, so one opacity
    .attr('stroke-opacity', (d) =>
      isLoop(d) ? linkOpacity(d.source) : null,
    )
    .attr('stroke-width', linkStrokeWidth)
    //.attr('marker-end', 'url(#arrowhead)')
    .attr('opacity', (d) =>
      ((hoveredCluster !== null &&
        hoveredCluster !== undefined) ||
      (clickedCluster !== null &&
        clickedCluster !== undefined)
        ? d.source.cluster === hoveredCluster ||
          d.source.cluster === clickedCluster
          ? 1
          : 0.2
        : 1) * searchLinkFactor(d),
    );

  //transition code is based on https://vizhub.com/curran/parallel-coordinates-with-brushing?edit=files&file=parallelCoordinates.js
  const t = d3
    .transition()
    .duration(750)
    .ease(d3.easeLinear);

  !transform || transform.k <= zoomNameLimit
    ? networkGroup
        .selectAll('text.nodes')
        .data([])
        .join(
          (enter) => enter,
          (update) => update,
          (exit) =>
            exit.call((exit) =>
              exit
                .transition(t)
                .attr('opacity', 0)
                .remove(),
            ),
        )
    : networkGroup
        .selectAll('text.nodes')
        .data(viewableNodes, (d) => d.id)
        .join(
          (enter) =>
            enter
              .append('text')
              .attr('class', 'nodes')
              .attr('opacity', 0)
              .call((enter) =>
                enter.transition(t).attr('opacity', 1),
              ),
          (update) =>
            update.call((update) =>
              update.transition(t).attr('opacity', 1),
            ),
          (exit) => exit.remove(),
        )
        .attr('class', 'nodes')
        // just off the square's bottom-left corner (names only show zoomed in)
        .attr('x', (d) => d.x - halfSide(d) - 1)
        .attr('y', (d) => d.y + halfSide(d) + 1)
        .attr('text-anchor', 'end')
        .attr('dominant-baseline', 'hanging')
        .attr('font-size', textFontSize / transform.k)
        .attr('fill-opacity', (d) => (searchFaded(d) ? SEARCH_FADE : null))
        .text((d) => d.text);
};
