//import * as d3 from '../d3';

import {graph} from './graph.js';
import {body} from './body.js';
import {bodyData, organDict} from '../body/index.js';
import {asif_melted, gene_cluster, hi_union, TFLink_Ensembl_ID, gene_level_expression, loadTranscriptData, transcript_coverage, geneAsifSelect, takeUrlState,} from '../asif/index.js';
import {parseData, parseEdges, parsePackData,} from './parse.js';
import {simulate} from './simulate.js';
import {clusterLegend} from './clusterLegend.js';
import {nodeLegend} from './nodeLegend.js';
import {targetGraph} from './targetGraph.js';
import {targetTable} from './targetTable.js';
import {infoView} from './infoView.js';
import {logSlider} from '../asif/logSlider.js';
import {geneSuggest, wordAt} from './geneSuggest.js';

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
const VIEW_HEIGHT_MIN = 360; // the organ list, gene search and node legend need this
const VIEW_HEIGHT_MAX = 1400;
const VIEW_HEIGHT_KEY = 'tfGraphViewHeight';
// The row may only grow until the drag bar (HANDLE_SPACE incl. margins) and
// the bottom section's minimum height (styles.css .clicked-info-container)
// still fit in the window; any taller and the bar ends up off-screen.
// With the bottom section hidden, the row fills the window down to the bar.
const HANDLE_SPACE = 30;
const BOTTOM_MIN = 260;
const maxViewHeight = (bottom = BOTTOM_MIN) => {
  const view = document.querySelector('div.view-container');
  if (!view) return VIEW_HEIGHT_MAX;
  const top = view.getBoundingClientRect().top + window.scrollY;
  return Math.max(
    VIEW_HEIGHT_MIN,
    Math.min(
      VIEW_HEIGHT_MAX,
      Math.floor(window.innerHeight - top - HANDLE_SPACE - bottom),
    ),
  );
};
// Gene search text -> set of upper-case terms (split on commas,
// semicolons, whitespace and newlines)
const parseGeneSearch = (text) =>
  new Set(
    (text ?? '')
      .split(/[\s,;]+/)
      .map((term) => term.trim().toUpperCase())
      .filter(Boolean),
  );

// Names the gene search suggests: the genes in the current graph, or every
// TF before an organ is picked (set on each render)
const ALL_GENE_NAMES = [...new Set(asif_melted.map((d) => d['Gene Name']))];
let searchCandidates = ALL_GENE_NAMES;

// Whether the bottom section (gene table, targets, target graph) is
// hidden; remembered in this browser
const DETAILS_HIDDEN_KEY = 'tfGraphDetailsHidden';
const savedDetailsHidden = () => {
  try {
    return localStorage.getItem(DETAILS_HIDDEN_KEY) === 'true';
  } catch {
    return false;
  }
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
    // Gene ID to select once the layout exists (carried over a Gene ASIF
    // switch)
    pendingGene,
    showUnconnected = false,
    viewHeight: savedHeight,
    detailsHidden,
  } = state;

  if (savedHeight === undefined) {
    setState((state) => ({
      ...state,
      viewHeight: savedViewHeight(),
      detailsHidden: savedDetailsHidden(),
    }));
    return;
  }
  // Drawn height: the chosen one, but no taller than the window allows
  // (the window may be smaller than when it was chosen); all the room
  // there is when the bottom section is hidden
  const viewHeight = detailsHidden
    ? maxViewHeight(0)
    : clampViewHeight(savedHeight);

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

  // Empty space above the organ list, so the menus line up with the graph
  menusContainer
    .selectAll('div.menu-spacer')
    .data([null])
    .join('div')
    .attr('class', 'menu-spacer col-auto')
    .style('width', `${bodyWidth}px`);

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

  // Max or weighted-mean gene ASIF (reloads the page, keeping the organ,
  // highlighted gene cluster, expression limit, selected gene and search)
  geneAsifSelect(
    menusContainer
      .selectAll('div.gene-asif-container')
      .data([null])
      .join('div')
      .attr('class', 'gene-asif-container col-auto'),
    {
      keepState: () => ({
        organ: clickedOrgan,
        cluster: clickedCluster,
        limit: filterLimit,
        gene: clickedNode?.[0]?.id,
        search: geneSearch || undefined,
      }),
    },
  );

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

  // Bar right under the view row (inserted before the info section,
  // whichever was created first): drag handle + button that hides or shows
  // the info section. The handle is hidden along with the section, since
  // the row then fills the window.
  const viewBar = containerSelection
    .selectAll('div.view-bar')
    .data([null])
    .join((enter) =>
      enter
        .insert('div', 'div.clicked-info-container')
        .attr('class', 'view-bar')
        .call((bar) =>
          bar
            .append('div')
            .attr('class', 'view-resize-handle')
            .attr('title', 'Drag to change the graph height')
            .call(viewResizeDrag),
        )
        .call((bar) =>
          bar
            .append('button')
            .attr('type', 'button')
            .attr('class', 'details-toggle'),
        ),
    )
    .classed('details-hidden', detailsHidden);

  viewBar
    .select('button.details-toggle')
    .text(detailsHidden ? 'Show details ▴' : 'Hide details ▾')
    .attr(
      'title',
      detailsHidden
        ? 'Show the gene and target tables under the graph'
        : 'Hide the gene and target tables and make the graph taller',
    )
    // Re-runs the layout from the current positions, to fit the new height
    .on('click', () => {
      try {
        localStorage.setItem(DETAILS_HIDDEN_KEY, !detailsHidden);
      } catch {}
      setState((s) => ({
        ...s,
        detailsHidden: !detailsHidden,
        keepData: true,
        freezeSim: false,
      }));
    });

  // The organ column starts at the top of the menus row (the menus leave
  // that corner empty, see menu-spacer), so it's taller than the graph row
  // by the menus' height
  const bodyLift = menusContainer.node().offsetHeight;
  const bodyColumnHeight = bodyHeight + bodyLift;
  const bodyGroup = viewDiv
    .selectAll('div.body')
    .data([null])
    .join('div')
    .attr('class', 'body')
    .style('margin-top', `${-bodyLift}px`);

  const bodySVG = bodyGroup
    .selectAll('svg.body')
    .data([null])
    .join('svg')
    .attr('class', 'body')
    .attr('width', bodyWidth)
    .attr('height', bodyColumnHeight)
    //.attr('preserveAspectRatio', 'none')
    .style('background', null);

  bodySVG.call(body, {
    bodyData,
    organDict,
    width: bodyWidth,
    height: bodyColumnHeight,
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

  // Gene search box under the organ list, as wide as the list and filling
  // the rest of the row's height (the body figure is to its right)
  const legendBox = bodySVG.select('g.legend').node().getBBox();
  const searchTop = Math.ceil(25 + legendBox.y + legendBox.height + 12);
  const geneSearchDiv = bodyGroup
    .selectAll('div.gene-search-container')
    .data([null])
    .join((enter) =>
      enter
        .append('div')
        .attr('class', 'gene-search-container')
        .call((div) =>
          div
            .append('label')
            .attr('class', 'form-label')
            .attr('for', 'geneSearch')
            .text('Gene search'),
        )
        .call((div) =>
          div
            .append('textarea')
            .attr('class', 'form-control form-control-sm')
            .attr('id', 'geneSearch')
            .attr('spellcheck', 'false')
            .attr('placeholder', 'Gene names or Ensembl IDs, one per line or comma-separated')
            // Only when the box is created: search text carried over a
            // Gene ASIF switch
            .property('value', geneSearch ?? '')
            .on('input', (event) =>
              setState((state) => ({
                ...state,
                geneSearch: event.target.value,
                keepData: true,
                freezeSim: true,
              })),
            )
            // The note skips the word being typed; count it once the box
            // loses focus
            .on('blur', () =>
              setState((state) => ({ ...state, keepData: true, freezeSim: true })),
            ),
        )
        .call((div) => div.append('div').attr('class', 'gene-search-note'))
        // .each, not .call: runs only for a newly created box (.call would
        // also run on later renders, with an empty selection)
        .each(function () {
          const list = document.createElement('div');
          list.className = 'gene-suggestions';
          this.appendChild(list);
          geneSuggest(this.querySelector('textarea'), list, () => searchCandidates);
        }),
    )
    .style('top', `${searchTop}px`)
    .style('left', '15px')
    .style('width', `${legendBox.x + legendBox.width}px`)
    .style('height', `${bodyColumnHeight - searchTop - 5}px`);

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
    const box = simulate({
      nodes: filteredNodes,
      links,
      linkGap: 12,
      linkIterations: 2,
      manyBodyStrength: -100,
      manyBodyMaxDist: 150,
      collidePadding: 3,
      collideIterations: 2,
      gravity: 0.03,
      aspect: netGraphWidth / netGraphHeight,
      velocityDecay: 0.4,
      componentPadding: 6,
      centerX: netGraphWidth / 2,
      centerY: netGraphHeight / 2,
    });
    // Zoom so the whole layout fits the view (never zoom in past 1), and
    // keep d3's zoom state on the SVG in step with state.transform
    if (box) {
      const margin = 10;
      const k = Math.min(
        1,
        (netGraphWidth - 2 * margin) / (box.x1 - box.x0),
        (netGraphHeight - 2 * margin) / (box.y1 - box.y0),
      );
      const fit = d3.zoomIdentity
        .translate(netGraphWidth / 2, netGraphHeight / 2)
        .scale(k)
        .translate(-(box.x0 + box.x1) / 2, -(box.y0 + box.y1) / 2);
      graphSvg.property('__zoom', fit);
      setState((state) => ({
        ...state,
        transform: fit,
        keepData: true,
        freezeSim: true,
      }));
      return;
    }
  }

  // Select the gene carried over a Gene ASIF switch, now that its node
  // exists (nothing if it isn't in this graph)
  if (pendingGene && nodes) {
    const node = filteredNodes.find((d) => d.id === pendingGene);
    setState((state) => ({
      ...state,
      pendingGene: undefined,
      clickedNodes: node ? [node] : null,
      keepData: true,
      freezeSim: true,
    }));
    return;
  }
  //graphSvg.attr('transform', transform);

  //zoom code from https://vizhub.com/curran/d6f1170765c84a498caa6ea11403e3be
  const zoomBehavior = d3
    .zoom()
    .scaleExtent([0.2, 15])
    .on('zoom', (event) => {
      setState((state) => ({
        ...state,
        transform: event.transform,
        freezeSim: true,
      }));
    });

  // Select a gene, or (null) clear the selection
  const setClickedNode = (clickedNode) => {
    setState((state) => ({
      ...state,
      clickedNodes: clickedNode ? [clickedNode] : null,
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
  // Gene search: highlight the listed genes, matched by exact name or
  // Ensembl ID (any case), among the nodes shown (so it follows the
  // unconnected switch and the expression limit); the rest are faded.
  // List the ones not found.
  searchCandidates = nodes ? filteredNodes.map((d) => d.text) : ALL_GENE_NAMES;
  const searchTerms = parseGeneSearch(geneSearch);
  const matchesSearch = (d) =>
    searchTerms.has(d.text.toUpperCase()) || searchTerms.has(d.id.toUpperCase());
  const searchedNodes = searchTerms.size ? filteredNodes.filter(matchesSearch) : [];
  let searchNote = '';
  if (searchTerms.size && nodes) {
    const found = new Set(
      searchedNodes.flatMap((d) => [d.text.toUpperCase(), d.id.toUpperCase()]),
    );
    // Leave out the word still being typed (at the cursor while the box has
    // focus) unless it already matches; the box redraws on blur to count it
    const box = document.getElementById('geneSearch');
    const typing =
      document.activeElement === box
        ? wordAt(box.value, box.selectionStart).word.toUpperCase()
        : '';
    const counted = [...searchTerms].filter(
      (term) => found.has(term) || term !== typing,
    );
    const missing = counted.filter((term) => !found.has(term));
    searchNote = counted.length
      ? `${counted.length - missing.length} of ${counted.length} found` +
        (missing.length ? `; not in this graph: ${missing.join(', ')}` : '')
      : '';
  }
  geneSearchDiv.select('div.gene-search-note').text(searchNote);

  graph(graphSvg, {
    nodes: filteredNodes,
    links,
    searchIds: searchTerms.size
      ? new Set(searchedNodes.map((d) => d.id))
      : null,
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
      // Kept short (the column is 100 px); the Gene ASIF menu says which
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
      // shorter color bar (ticks every 0.2) leaves room to space the
      // expression sizes so the largest don't touch
      colorHeight: 140,
      colorWidth: 20,
      colorTickNumber: 5,
      legendSpacing: 42,
      sizeNumber: 4,
      sizeSpacing: 6,
      sizePadding: 6,
      squares: !!transform && transform.k > zoomNameLimit,
      zoom: transform?.k ?? 1,
    });
  }


  const clickedInfoDiv = containerSelection
    .selectAll('div.clicked-info-container')
    .data([null])
    .join('div')
    .attr('class', 'flex-row clicked-info-container')
    .classed('is-hidden', detailsHidden);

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
  } else {
    // Nothing selected (e.g. the graph background was clicked): empty the
    // gene table, targets and target graph (and the gene table's cache
    // key, or picking the same gene again would skip rebuilding it)
    [infoDiv, targetTableDiv, targetDiv].forEach((div) =>
      div.attr('data-key', null).selectAll('*').remove(),
    );
  }

  // With the bottom section hidden, the row's room is only known once the
  // row is on the page (the first draw fell back to the maximum): redraw
  if (detailsHidden && viewHeight !== maxViewHeight(0)) {
    setState((s) => ({ ...s, keepData: true, freezeSim: true }));
  }
};

const container = document.getElementById("viz");

// View carried over a Gene ASIF switch: organ, highlighted gene cluster,
// selected gene (?organ=liver&cluster=N&gene=ENSG...), expression limit
// (?limit=TPM) and gene search text (?search=...)
const startState = (() => {
  const { organ, cluster, gene, limit, search } = takeUrlState([
    'organ', 'cluster', 'gene', 'limit', 'search',
  ]);
  const start = {};
  const limitValue = limit === null ? NaN : +limit;
  if (Number.isFinite(limitValue) && limitValue >= 0) start.filterLimit = limitValue;
  if (search) start.geneSearch = search;
  if (organ !== null && asif_melted.some((d) => d.Tissue === organ)) {
    start.clickedOrgan = organ;
    const n = cluster === null ? NaN : +cluster;
    if (Object.values(gene_cluster[0]).includes(n)) start.clickedCluster = n;
    if (gene) start.pendingGene = gene;
  }
  return start;
})();

let state = startState;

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