//import * as d3 from '../d3';

import {graph} from './graph.js';
import {body} from './body.js';
import {bodyData, organDict} from '../body/index.js';
import {asif_melted, gene_cluster, hi_union, TFLink_Ensembl_ID, gene_level_expression, loadTranscriptData, transcript_coverage,} from '../asif/index.js';
import {parseData, parseEdges, parsePackData,} from './parse.js';
import {simulate} from './simulate.js';
import {clusterLegend} from './clusterLegend.js';
import {nodeLegend} from './nodeLegend.js';
import {targetGraph} from './targetGraph.js';
import {targetTable} from './targetTable.js';
import {infoView} from './infoView.js';
import {logSlider} from '../asif/logSlider.js';

const transcript_data = await loadTranscriptData()

// Expression limit slider on a log scale (same as the heatmap's)
const {
  steps: SLIDER_STEPS,
  positionToLimit,
  limitToPosition,
  formatLimit,
} = logSlider({maxValue: d3.max(asif_melted, (d) => d.Expression)});

// Height of the body figure + network graph row (px), set by dragging the
// bar under it; remembered in this browser
const VIEW_HEIGHT_DEFAULT = 420;
const VIEW_HEIGHT_MIN = 360; // the organ list and node legend need this
const VIEW_HEIGHT_MAX = 1400;
const VIEW_HEIGHT_KEY = 'tfGraphViewHeight';
// The row may only grow until the drag bar (HANDLE_SPACE incl. margins) and
// the bottom section's minimum height (styles.css .clicked-info-container)
// still fit in the window; any taller and the bar ends up off-screen
const HANDLE_SPACE = 20;
const BOTTOM_MIN = 260;
const maxViewHeight = () => {
  const view = document.querySelector('div.view-container');
  if (!view) return VIEW_HEIGHT_MAX;
  const top = view.getBoundingClientRect().top + window.scrollY;
  return Math.max(
    VIEW_HEIGHT_MIN,
    Math.min(
      VIEW_HEIGHT_MAX,
      Math.floor(window.innerHeight - top - HANDLE_SPACE - BOTTOM_MIN),
    ),
  );
};
const clampViewHeight = (h) =>
  Math.round(Math.min(maxViewHeight(), Math.max(VIEW_HEIGHT_MIN, h)));
const savedViewHeight = () => {
  try {
    const h = +localStorage.getItem(VIEW_HEIGHT_KEY);
    return h ? clampViewHeight(h) : VIEW_HEIGHT_DEFAULT;
  } catch {
    return VIEW_HEIGHT_DEFAULT;
  }
};

// Drag bar: redraws at the new height while dragging; on release re-runs
// the layout (from the current positions, so it pulls nodes inside the new
// bounds rather than scrambling them) and saves the height
let dragStart = null;
const viewResizeDrag = d3
  .drag()
  .on('start', (event) => {
    dragStart = { y: event.y, height: clampViewHeight(state.viewHeight) };
  })
  .on('drag', (event) =>
    setState((s) => ({
      ...s,
      viewHeight: clampViewHeight(dragStart.height + event.y - dragStart.y),
      keepData: true,
      freezeSim: true,
    })),
  )
  .on('end', () => {
    setState((s) => ({ ...s, keepData: true, freezeSim: false }));
    try {
      localStorage.setItem(VIEW_HEIGHT_KEY, state.viewHeight);
    } catch {}
  });

// TF -> target edges for the small target graph, built once
const targetLinks = TFLink_Ensembl_ID.map((d) => ({
  source: d.TF,
  target: d.target,
  text: d.target_symbol,
}));

// Gene ID -> HPA expression row, one Map per tissue, built on first use
// (the HPA table has a row per gene and tissue, too big to search per render)
const expressionByTissue = new Map();
const tissueExpression = (tissue) => {
  if (!expressionByTissue.has(tissue)) {
    expressionByTissue.set(
      tissue,
      new Map(
        gene_level_expression
          .filter((d) => d.Tissue === tissue)
          .map((d) => [d.Gene, d]),
      ),
    );
  }
  return expressionByTissue.get(tissue);
};

// Target graph node size: log scale over HPA nTPM, 1 to 1,000,000 (HPA's
// highest is ~670,000); below 1 gets the smallest size
const targetRadiusScale = d3.scaleLog([1, 1e6], [3, 20]).clamp(true);

// Line opacity at a node: its PPI coverage (mean over the PPI domains of
// its highest-ASIF transcript in this tissue), 0 -> 0.1 (faint, not
// invisible), 1 -> fully opaque; no PPI domains -> fully opaque
const LINK_OPACITY_MIN = 0.1;
const linkOpacity = (node) =>
  Number.isNaN(node.ppiCoverage) || node.ppiCoverage === undefined
    ? 1
    : LINK_OPACITY_MIN + (1 - LINK_OPACITY_MIN) * node.ppiCoverage;

// Gene ID -> ASIF row (TFs only), one Map per tissue, built on first use
const asifByTissue = new Map();
const tissueAsif = (tissue) => {
  if (!asifByTissue.has(tissue)) {
    asifByTissue.set(
      tissue,
      new Map(
        asif_melted
          .filter((d) => d.Tissue === tissue)
          .map((d) => [d['Gene ID'], d]),
      ),
    );
  }
  return asifByTissue.get(tissue);
};

export const main = (container, { state, setState }) => {

  let width = state.dimensions?.width;
  let height = state.dimensions?.height;

  if (width === undefined || height === undefined) {
    width = container.clientWidth;
    height = container.clientHeight || window.innerHeight * 0.8;

    setState((s) => ({
      ...s,
      dimensions: { width, height },
    }));
  }

  const {
    transform,
    nodes,
    links,
    radiusScale,
    colorFillScale,
    colorStrokeScale,
    packData,
    keepData,
    freezeSim,
    clickedCluster,
    hoveredCluster,
    clickedOrgan,
    hoveredOrgan,
    clickedNodes: clickedNode,
    filterLimit,
    geneSearch,
    showUnconnected = false,
    viewHeight: savedHeight,
  } = state;

  if (savedHeight === undefined) {
    setState((state) => ({ ...state, viewHeight: savedViewHeight() }));
    return;
  }
  // Drawn height: the chosen one, but no taller than the window allows
  // (the window may be smaller than when it was chosen)
  const viewHeight = clampViewHeight(savedHeight);

  if (filterLimit === undefined) {
    setState((state) => ({
      ...state,
      filterLimit: 1,
    }));
    return;
  }

  const nodeLegendWidth = 100;
  const nodeLegendHeight = viewHeight;

  const bodyWidth = 360;
  const bodyHeight = viewHeight;

  const netGraphX = bodyWidth;
  const netGraphY = 0;
  const netGraphWidth = width - netGraphX - nodeLegendWidth;
  const netGraphHeight = viewHeight;

  const simMinX = 10;
  const simMaxX = netGraphWidth - 10;
  const simMinY = 10;
  const simMaxY = netGraphHeight - 10;

  //zooming in and out once gets the transform scale to 0.999...
  const zoomNameLimit = 1.0;

  //based on https://vizhub.com/curran/multiple-menus-with-d3 and https://vizhub.com/curran/menu-with-d3
  const containerSelection = d3
    .select(container)
    .attr('class', 'ui-elements-container');

  const menusContainer = containerSelection
    .selectAll('div.menus-container')
    .data([null])
    .join('div')
    .attr('class', 'menus-container row g-6');

  const filterRangeDiv = menusContainer
    .selectAll('div.filter-range-container')
    .data([null])
    .join('div')
    .attr('class', 'filter-range-container col');

  filterRangeDiv
    .selectAll('label')
    .data([null])
    .join('label')
    .attr('class', 'form-label')
    .attr('for', 'filterRange')
    .text(`Expression Limit: ${formatLimit(filterLimit)}`);

  filterRangeDiv
    .selectAll('input')
    .data([null])
    .join('input')
    .attr('type', 'range')
    .attr('class', 'form-range')
    .attr('id', 'filterRange')
    .attr('min', 0)
    .attr('max', SLIDER_STEPS)
    .attr('step', 1)
    .property('value', limitToPosition(filterLimit))
    .on('input', (event) =>
      setState((state) => ({
        ...state,
        filterLimit: positionToLimit(+event.target.value),
        freezeSim: true,
      })),
    )
    .on('change', (event) =>
      setState((state) => ({
        ...state,
        filterLimit: positionToLimit(+event.target.value),
        keepData: false,
        freezeSim: false,
      })),
    );

  const geneSearchDiv = menusContainer
    .selectAll('div.gene-search-container')
    .data([null])
    .join('div')
    .attr('class', 'gene-search-container col');

  geneSearchDiv
    .selectAll('label')
    .data([null])
    .join('label')
    .attr('class', 'form-label')
    .attr('for', 'geneSearch')
    .text(`Gene Search:`);

  geneSearchDiv
    .selectAll('input')
    .data([null])
    .join('input')
    .attr('type', 'text')
    .attr('class', 'form-text')
    .attr('id', 'geneSearch')
    .on('input', (event) => {
      const searchText = event.target.value;
      if (searchText || searchText !== '') {
        setState((state) => ({
          ...state,
          geneSearch: searchText,
        }));
      } else {
        setState((state) => ({
          ...state,
          geneSearch: undefined,
        }));
      }
    });

  // Switch: also show genes with no interactions among the shown genes
  const unconnectedDiv = menusContainer
    .selectAll('div.unconnected-toggle')
    .data([null])
    .join('div')
    .attr('class', 'unconnected-toggle col form-check form-switch');

  unconnectedDiv
    .selectAll('input')
    .data([null])
    .join('input')
    .attr('type', 'checkbox')
    .attr('class', 'form-check-input')
    .attr('role', 'switch')
    .attr('id', 'showUnconnected')
    .property('checked', showUnconnected)
    // Re-run the layout with the new set of nodes
    .on('change', (event) =>
      setState((state) => ({
        ...state,
        showUnconnected: event.target.checked,
        keepData: true,
        freezeSim: false,
      })),
    );

  unconnectedDiv
    .selectAll('label')
    .data([null])
    .join('label')
    .attr('class', 'form-check-label')
    .attr('for', 'showUnconnected')
    .text('Show unconnected genes');

  const setClickedCluster = (clickedCluster) => {
    setState((state) => ({
      ...state,
      clickedCluster,
      keepData: true,
      freezeSim: true,
    }));
  };

  const setHoveredCluster = (hoveredCluster) => {
    setState((state) => ({
      ...state,
      hoveredCluster,
      keepData: true,
      freezeSim: true,
    }));
  };

  const clusterLegendDiv = menusContainer
    .selectAll('div.cluster-legend')
    .data([null])
    .join('div')
    .attr('class', 'cluster-legend col');

  if (nodes) {
    const clusterLegendSvg = clusterLegendDiv
      .selectAll('svg.cluster-legend')
      .data([null])
      .join('svg')
      .attr('class', 'cluster-legend')
      .attr('width', 360)
      .attr('height', 50);

    clusterLegend(clusterLegendSvg, {
      colorScale: colorStrokeScale,
      legendLabel: 'Cluster',
      legendLabelY: 20,
      legendPadding: 70,
      tickSpacing: 25,
      legendCircleRadius: 5,
      tickPadding: 10,
      hoveredCluster,
      setHoveredCluster,
      clickedCluster,
      setClickedCluster,
    });
  }

  const setClickedOrgan = (clickedOrgan) => {
    setState((state) => ({
      ...state,
      transform: undefined,
      clickedOrgan,
      keepData: false,
      freezeSim: false,
    }));
  };

  const setHoveredOrgan = (hoveredOrgan) => {
    setState((state) => ({
      ...state,
      hoveredOrgan,
      keepData: true,
      freezeSim: true,
    }));
  };

  const viewDiv = containerSelection
    .selectAll('div.view-container')
    .data([null])
    .join('div')
    .attr('class', 'flex-row view-container');

  // Drag bar right under the view row (inserted before the info section,
  // whichever was created first)
  containerSelection
    .selectAll('div.view-resize-handle')
    .data([null])
    .join((enter) =>
      enter
        .insert('div', 'div.clicked-info-container')
        .attr('class', 'view-resize-handle')
        .attr('title', 'Drag to change the graph height')
        .call(viewResizeDrag),
    );

  const bodyGroup = viewDiv
    .selectAll('div.body')
    .data([null])
    .join('div')
    .attr('class', 'body');

  const bodySVG = bodyGroup
    .selectAll('svg.body')
    .data([null])
    .join('svg')
    .attr('class', 'body')
    .attr('width', bodyWidth)
    .attr('height', bodyHeight)
    //.attr('preserveAspectRatio', 'none')
    .style('background', null);

  bodySVG.call(body, {
    bodyData,
    organDict,
    width: bodyWidth,
    height: bodyHeight,
    legendLabel: 'Organ',
    legendLabelFontSize: 22,
    legendX: 15,
    legendY: 25,
    legendPadding: 13,
    legendFontSize: 12,
    legendColumns: 2,
    legendColumnWidth: 105,
    tickSpacing: 13,
    tickPadding: 0,
    clickedOrgan,
    setClickedOrgan,
    hoveredOrgan,
    setHoveredOrgan,
  });

  if (!keepData) {
    if (clickedOrgan) {
      const filteredData = asif_melted.filter(
        (d) =>
          d.Tissue === clickedOrgan &&
          d.Expression >= filterLimit,
      );
      const {
        nodes,
        radiusScale,
        colorFillScale,
        colorStrokeScale,
      } = parseData({
        data: filteredData,
        id: (d) => d['Gene ID'],
        text: (d) => d['Gene Name'],
        simMinX,
        simMaxX,
        simMinY,
        simMaxY,
        radiusValue: (d) => d.Expression,
        radiusExtent: [3, 20],
        nodeFillValue: (d) => d.ASIF,
        nodeStrokeValue: gene_cluster[0],
      });
      // PPI coverage of each gene's highest-ASIF transcript here (nodes
      // are in data order); sets the line opacity at that end
      nodes.forEach((node, i) => {
        node.ppiCoverage = filteredData[i]['PPI Coverage'];
      });
      setState((state) => ({
        ...state,
        nodes,
        radiusScale,
        colorFillScale,
        colorStrokeScale,
        links: parseEdges({
          data: filteredData,
          dataID: (d) => d['Gene ID'],
          edges: hi_union,
          sourceValue: (d) => d.source,
          targetValue: (d) => d.target,
          edgeColorValue: (d) => d.coverage,
        }),
        packData: parsePackData({
          data: filteredData,
          dataID: (d) => d['Gene ID'],
          subData: transcript_data.filter(
            (d) => d.Tissue === clickedOrgan,
          ),
          parentID: (d) => d.Gene,
          childID: (d) => d.Transcript,
          radiusValue: (d) => d.Expression,
          colorValue: (d) => d.ASIF,
        }),
        keepData: true,
      }));
      return;
    } else {
      setState((state) => ({
        ...state,
        nodes: null,
        links: null,
        keepData: true,
      }));
    }
  }

  const graphDiv = viewDiv
    .selectAll('div.graph-container')
    .data([null])
    .join('div')
    .attr('class', 'graph-container');

  const graphSvg = graphDiv
    .selectAll('svg.graph')
    .data([null])
    .join('svg')
    .attr('class', 'graph')
    .attr('x', netGraphX)
    .attr('y', netGraphY)
    .attr('width', netGraphWidth)
    .attr('height', netGraphHeight);

  // Nodes with at least one link, unless unconnected ones are switched on.
  // Link ends are IDs before the first layout and node objects after it.
  const linkedIds = new Set(
    (links ?? []).flatMap((link) => [
      link.source.id ?? link.source,
      link.target.id ?? link.target,
    ]),
  );
  const filteredNodes = nodes
    ? showUnconnected
      ? nodes
      : nodes.filter((node) => linkedIds.has(node.id))
    : [];

  if (!freezeSim && clickedOrgan) {
    simulate({
      nodes: filteredNodes,
      links,
      netGraphWidth,
      netGraphHeight,
      simMinX,
      simMaxX,
      simMinY,
      simMaxY,
      linkDistance: 30,
      linkStrength: 0.9,
      linkIterations: 10,
      manyBodyStrength: -150,
      manyBodyMinDist: 1,
      manyBodyMaxDist: (d) => d.r + 60,
      collideRadius: (d) => d.r + 15,
      centerX: netGraphWidth / 2,
      centerY: netGraphHeight / 2,
      centerStrength: 0.6,
      strengthXY: 0.5,
      velocityDecay: 0.8,
    });
  }
  //graphSvg.attr('transform', transform);

  //zoom code from https://vizhub.com/curran/d6f1170765c84a498caa6ea11403e3be
  const zoomBehavior = d3
    .zoom()
    .scaleExtent([0.75, 15])
    .on('zoom', (event) => {
      setState((state) => ({
        ...state,
        transform: event.transform,
        freezeSim: true,
      }));
    });

  const setClickedNode = (clickedNode) => {
    setState((state) => ({
      ...state,
      clickedNodes: [clickedNode],
      keepData: true,
      freezeSim: true,
    }));
    return;
    if (!clickedNode || clickedNode.length === 0) {
      // console.log(clickedNodes);
      // console.log('empty clicked nodes');
      setState((state) => ({
        ...state,
        clickedNodes: [clickedNode],
        keepData: true,
        freezeSim: true,
      }));
    } else if (clickedNode.includes(clickedNode)) {
      // console.log('removing');
      setState((state) => ({
        ...state,
        clickedNodes: clickedNode.filter(
          (d) => d.id !== clickedNode.id,
        ),
        keepData: true,
        freezeSim: true,
      }));
    } else {
      // console.log('pushing');
      clickedNode.push(clickedNode);
      setState((state) => ({
        ...state,
        clickedNodes: [clickedNode],
        keepData: true,
        freezeSim: true,
      }));
    }
  };

  graphSvg.call(zoomBehavior);

  //console.log(nodes);
  graph(graphSvg, {
    // Search within the nodes shown (so it follows the unconnected switch)
    nodes: geneSearch
      ? filteredNodes.filter((d) =>
          d.text
            .toLowerCase()
            .includes(geneSearch.toLowerCase()),
        )
      : filteredNodes,
    links,
    packData,
    nodeStrokeWidth: 3,
    linkStrokeWidth: 2.5,
    textFontSize: 18,
    transform,
    zoomNameLimit,
    hoveredCluster,
    clickedCluster,
    setClickedNode,
    setState,
    selectedIds: (clickedNode ?? []).filter(Boolean).map((d) => d.id),
    linkOpacity,
  });

  const nodeLegendDiv = viewDiv
    .selectAll('div.nodeLegend')
    .data([null])
    .join('div')
    .attr('class', 'nodeLegend');

  const nodeLegendSvg = nodeLegendDiv
    .selectAll('svg.nodeLegend')
    .data([null])
    .join('svg')
    .attr('class', 'nodeLegend')
    .attr('width', nodeLegendWidth)
    .attr('height', nodeLegendHeight);

  if (nodes) {
    nodeLegend(nodeLegendSvg, {
      colorScale: colorFillScale,
      colorLabel: 'ASIF score',
      sizeScale: radiusScale,
      sizeLabel: 'Expression',
      legendLabelFontSize: 16,
      legendPadding: 20,
      legendX: 10,
      legendY: 15,
      legendFontSize: 12,
      colorNumber: 100,
      colorPadding: 15,
      colorHeight: 180,
      colorWidth: 20,
      colorTickNumber: 8,
      legendSpacing: 35,
      sizeNumber: 4,
      sizeSpacing: 28,
      sizePadding: 17,
    });
  }


  const clickedInfoDiv = containerSelection
    .selectAll('div.clicked-info-container')
    .data([null])
    .join('div')
    .attr('class', 'flex-row clicked-info-container');

  // Left to right: gene/transcript table, targets table, target graph
  const infoDiv = clickedInfoDiv
    .selectAll('div.info-container')
    .data([null])
    .join('div')
    .attr('class', 'info-container');

  const targetTableDiv = clickedInfoDiv
    .selectAll('div.target-table-container')
    .data([null])
    .join('div')
    .attr('class', 'target-table-container');

  const targetDiv = clickedInfoDiv
    .selectAll('div.targetGraph')
    .data([null])
    .join('div')
    .attr('class', 'targetGraph');

  const heatmapDiv = clickedInfoDiv
    .selectAll('div.heatmap-container')
    .data([null])
    .join('div')
    .attr('class', 'heatmap-container');

  if (clickedNode) {
    targetGraph(targetDiv, {
      nodes,
      clickedNode,
      links: targetLinks,
      geneExpression: tissueExpression(clickedOrgan),
      textValue: (d) => d["Gene name"],
      radiusValue: (d) => d.nTPM,
      radiusScale: targetRadiusScale,
    });

    infoView(infoDiv, {
      nodes: clickedNode,
      data: asif_melted,
      subData: transcript_data,
      tissue: clickedOrgan,
      coverage: transcript_coverage,
    });

    targetTable(targetTableDiv, {
      tf: clickedNode[0],
      links: targetLinks,
      geneExpression: tissueExpression(clickedOrgan),
      asifByGene: tissueAsif(clickedOrgan),
      shownIds: new Set(filteredNodes.map((d) => d.id)),
      onSelectGene: (id) =>
        setClickedNode(filteredNodes.find((d) => d.id === id)),
    });
  }
};

const container = document.getElementById("viz");

let state = {};

const setState = (updater) => {
  state = updater(state);
  main(container, { state, setState });
};

main(container, {
  state,
  setState
});

// Redraw when the window height changes, so the graph row shrinks if the
// drag bar would otherwise end up off-screen (keeps the layout)
let lastWindowHeight = window.innerHeight;
window.addEventListener('resize', () => {
  if (window.innerHeight === lastWindowHeight) return;
  lastWindowHeight = window.innerHeight;
  setState((s) => ({ ...s, keepData: true, freezeSim: true }));
});