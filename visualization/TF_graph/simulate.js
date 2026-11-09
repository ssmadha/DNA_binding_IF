//import * as d3 from 'd3';

// Force layout, then the connected components packed side by side.
// Moves the nodes in place (sets x, y); returns the bounding box of the
// layout including node radii, or null when there are no nodes.
export const simulate = ({
  nodes,
  links,
  linkIDs = (d) => d.id,
  linkGap,
  linkIterations,
  manyBodyStrength,
  manyBodyMaxDist,
  collidePadding,
  collideIterations,
  gravity,
  aspect,
  velocityDecay,
  componentPadding,
  centerX,
  centerY,
}) => {
  if (!nodes.length) return null;

  // Spread wide in a wide view: pull harder vertically than horizontally
  const gravityX = gravity / aspect;
  const gravityY = gravity * aspect;

  const sim = d3
    .forceSimulation(nodes)
    .force(
      'link',
      // default strength (1 / degree of the less-connected end) keeps hubs
      // from being pulled rigid; distance leaves a set gap between edges
      d3
        .forceLink(links)
        .id(linkIDs)
        .distance((l) => l.source.r + l.target.r + linkGap)
        .iterations(linkIterations),
    )
    .force(
      'charge',
      d3
        .forceManyBody()
        .strength(manyBodyStrength)
        .distanceMax(manyBodyMaxDist),
    )
    .force(
      'collide',
      d3
        .forceCollide()
        .radius((d) => d.r + collidePadding)
        .iterations(collideIterations),
    )
    .force('x', d3.forceX(centerX).strength(gravityX))
    .force('y', d3.forceY(centerY).strength(gravityY))
    .velocityDecay(velocityDecay)
    .stop();

  const nTicks = Math.ceil(
    Math.log(sim.alphaMin()) / Math.log(1 - sim.alphaDecay()),
  );
  sim.tick(nTicks);

  // Connected components (union-find over the links; after the simulation
  // the link ends are node objects)
  const parent = new Map(nodes.map((n) => [n, n]));
  const find = (n) => {
    while (parent.get(n) !== n) {
      parent.set(n, parent.get(parent.get(n)));
      n = parent.get(n);
    }
    return n;
  };
  links.forEach((l) => {
    if (parent.has(l.source) && parent.has(l.target)) {
      parent.set(find(l.source), find(l.target));
    }
  });
  const groups = d3.groups(nodes, find).map(([, members]) => members);

  // Each component's bounding box (with padding), largest component first
  const boxes = groups
    .map((members) => {
      const x0 = d3.min(members, (n) => n.x - n.r) - componentPadding;
      const y0 = d3.min(members, (n) => n.y - n.r) - componentPadding;
      return {
        members,
        x0,
        y0,
        w: d3.max(members, (n) => n.x + n.r) + componentPadding - x0,
        h: d3.max(members, (n) => n.y + n.r) + componentPadding - y0,
      };
    })
    .sort((a, b) => b.members.length - a.members.length || b.w * b.h - a.w * a.h);

  // Largest component in the middle; the rest stacked in columns to its
  // right and left (each side gets the next box while it has less area
  // than the other), each column centered vertically. Columns are as tall
  // as the largest component, or taller when there are so many small
  // components (e.g. unconnected genes shown) that the layout would
  // otherwise be much wider than the view. left/top are each box's new
  // top-left corner.
  const [main, ...rest] = boxes;
  main.left = -main.w / 2;
  main.top = -main.h / 2;
  const colHeight = Math.max(
    main.h,
    d3.max(rest, (b) => b.h) ?? 0,
    1.1 * Math.sqrt(d3.sum(boxes, (b) => b.w * b.h) / aspect),
  );
  const side = (dir) => ({ dir, edge: (dir * main.w) / 2, column: [], used: 0, width: 0, area: 0 });
  const sides = [side(1), side(-1)];
  const closeColumn = (s) => {
    const shift = (colHeight - s.used) / 2;
    s.column.forEach((b) => {
      b.top += shift;
      b.left = s.dir > 0 ? s.edge : s.edge - b.w;
    });
    s.edge += s.dir * s.width;
    s.column = [];
    s.used = 0;
    s.width = 0;
  };
  rest.forEach((b) => {
    const s = sides[0].area <= sides[1].area ? sides[0] : sides[1];
    if (s.column.length && s.used + b.h > colHeight) closeColumn(s);
    b.top = -colHeight / 2 + s.used;
    s.column.push(b);
    s.used += b.h;
    s.width = Math.max(s.width, b.w);
    s.area += b.w * b.h;
  });
  sides.forEach((s) => s.column.length && closeColumn(s));

  boxes.forEach((b) => {
    b.members.forEach((n) => {
      n.x += b.left - b.x0 + centerX;
      n.y += b.top - b.y0 + centerY;
    });
  });

  return {
    x0: d3.min(nodes, (n) => n.x - n.r),
    x1: d3.max(nodes, (n) => n.x + n.r),
    y0: d3.min(nodes, (n) => n.y - n.r),
    y1: d3.max(nodes, (n) => n.y + n.r),
  };
};