// Log-scaled expression slider, shared by the heatmap and the TF graph.
// Slider position 0 = no limit; positions 1..steps run log-evenly from
// minValue to maxValue. Limits are rounded to 2 significant digits.
export const logSlider = ({ minValue = 0.1, maxValue, steps = 200 }) => {
  const scale = d3.scaleLog([minValue, maxValue], [1, steps]);
  return {
    steps,
    positionToLimit: (p) =>
      p <= 0 ? 0 : +scale.invert(p).toPrecision(2),
    limitToPosition: (limit) =>
      limit <= 0 ? 0 : Math.round(scale(limit)),
    formatLimit: (limit) =>
      limit === 0 ? 'none' : `${d3.format('~g')(limit)} TPM`,
  };
};