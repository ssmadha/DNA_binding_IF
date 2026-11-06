//import * as d3 from 'd3';

export const simulate = ({
  nodes,
  links,
  linkIDs = (d) => d.id,
  netGraphWidth,
  netGraphHeight,
  simMinX,
  simMaxX,
  simMinY,
  simMaxY,
  linkDistance,
  linkStrength,
  linkIterations,
  manyBodyStrength,
  manyBodyMinDist,
  manyBodyMaxDist,
  collideRadius,
  centerX,
  centerY,
  centerStrength,
  strengthXY,
  velocityDecay,
}) => {
  // Pull toward the center at full strength when a node is outside the
  // bounds, half strength inside. (Was `&&`, which is never true, so every
  // node always got half strength.)
  const strengthX = (d) =>
    d.x < simMinX || d.x > simMaxX ? strengthXY : strengthXY / 2;
  const strengthY = (d) =>
    d.y < simMinY || d.y > simMaxY ? strengthXY : strengthXY / 2;

  const sim = d3
    .forceSimulation(nodes)
    .force(
      'link',
      d3
        .forceLink(links)
        .id(linkIDs)
        .distance(linkDistance)
        .strength(linkStrength)
        .iterations(linkIterations),
    )
    .force(
      'charge',
      d3
        .forceManyBody()
        .strength(manyBodyStrength)
        .distanceMin(manyBodyMinDist)
        .distanceMax(manyBodyMaxDist),
    )
    .force(
      'collide',
      d3.forceCollide().radius(collideRadius),
    )
    // .force(
    //   'center',
    //   d3
    //     .forceCenter(centerX, centerY)
    //     .strength(centerStrength),
    // )
    .force(
      'x',
      d3
        .forceX(centerX)
        .strength(strengthX),
    )
    .force(
      'y',
      d3
        .forceY(centerY)
        .strength(strengthY),
    )
    .velocityDecay(velocityDecay)
    .stop();
  // .on('tick', () =>
  //   graph(graphGroup, {
  //     nodes,
  //     links,
  //     transform,
  //     setState,
  //   }),
  //);

  // d3 evaluates force strengths once, from the starting positions, so
  // re-apply them every tick to follow nodes as they move in or out
  const nTicks = Math.ceil(
    Math.log(sim.alphaMin()) / Math.log(1 - sim.alphaDecay()),
  );
  for (let i = 0; i < nTicks; i++) {
    sim.force('x').strength(strengthX);
    sim.force('y').strength(strengthY);
    sim.tick();
  }
};
