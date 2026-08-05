/**
 * Interpolation used to put every marker on a shared time grid.
 *
 * Both routines are written out longhand rather than pulled from a library.
 * That is a deliberate choice: the Python reference these are ported from was
 * itself written longhand so the two could be compared line for line, and the
 * fixtures demand agreement to six decimal places. A library would also be a
 * dependency whose exact boundary behaviour we would have to verify anyway.
 *
 * A note on `!` below. The project runs with `noUncheckedIndexedAccess`, which
 * types every array read as possibly `undefined` — a genuinely useful guard in
 * index-heavy numerical code. Inside these two kernels the bounds are provable
 * from the loop conditions, so the assertion is used and the reason recorded
 * here rather than scattering `?? 0` through the arithmetic, where a stray
 * zero would be indistinguishable from a real value.
 */

/**
 * Index of the interval `[x[i], x[i+1])` containing `v`, clamped to a valid
 * interval at both ends.
 *
 * Equivalent to numpy's `clip(searchsorted(x, v, side='right') - 1, 0, n - 2)`.
 * "Right" matters at knots: a value sitting exactly on `x[j]` belongs to the
 * interval starting at `j`, not the one ending there.
 */
function intervalIndex(x: Float64Array, v: number): number {
  let lo = 0;
  let hi = x.length;
  while (lo < hi) {
    const mid = (lo + hi) >>> 1;
    if (x[mid]! <= v) lo = mid + 1;
    else hi = mid;
  }
  const i = lo - 1;
  if (i < 0) return 0;
  const last = x.length - 2;
  return i > last ? last : i;
}

function assertInterpolable(x: Float64Array, y: Float64Array): void {
  if (x.length !== y.length) {
    throw new RangeError(`Interpolation needs matching inputs, got ${x.length} and ${y.length}.`);
  }
  if (x.length < 2) {
    throw new RangeError('Interpolation needs at least two samples.');
  }
}

/**
 * Natural cubic spline through `(x, y)`, evaluated at `xi`.
 *
 * "Natural" means the second derivative is pinned to zero at both ends, which
 * is the boundary condition MATLAB's `spline`-family defaults and the Python
 * reference both use.
 *
 * The second derivatives come from a tridiagonal system solved with the Thomas
 * algorithm — a forward sweep that eliminates the subdiagonal, then a backward
 * sweep that substitutes. It is O(n) rather than the O(n^3) of a general solve,
 * which is why spline interpolation is cheap enough to run on every marker of
 * every frame while a slider is being dragged.
 *
 * With exactly two samples the system is empty and this degenerates to straight
 * linear interpolation, which is the correct answer rather than a special case.
 */
export function naturalCubicSpline(
  x: Float64Array,
  y: Float64Array,
  xi: Float64Array,
): Float64Array {
  assertInterpolable(x, y);
  const n = x.length;

  const h = new Float64Array(n - 1);
  for (let i = 0; i < n - 1; i += 1) h[i] = x[i + 1]! - x[i]!;

  // Right-hand side: the change in slope either side of each interior knot.
  const alpha = new Float64Array(n);
  for (let i = 1; i < n - 1; i += 1) {
    alpha[i] = 3 * ((y[i + 1]! - y[i]!) / h[i]! - (y[i]! - y[i - 1]!) / h[i - 1]!);
  }

  // Forward sweep. `c` holds the modified superdiagonal, `d` the modified rhs.
  const c = new Float64Array(n);
  const d = new Float64Array(n);
  for (let i = 1; i < n - 1; i += 1) {
    const denom = 2 * (x[i + 1]! - x[i - 1]!) - h[i - 1]! * c[i - 1]!;
    c[i] = h[i]! / denom;
    d[i] = (alpha[i]! - h[i - 1]! * d[i - 1]!) / denom;
  }

  // Backward substitution. m[0] and m[n-1] stay zero: the natural boundary.
  const m = new Float64Array(n);
  for (let i = n - 2; i > 0; i -= 1) m[i] = d[i]! - c[i]! * m[i + 1]!;

  const out = new Float64Array(xi.length);
  for (let k = 0; k < xi.length; k += 1) {
    const v = xi[k]!;
    const i = intervalIndex(x, v);
    const dx = v - x[i]!;
    const hi = h[i]!;
    const a = y[i]!;
    const b = (y[i + 1]! - y[i]!) / hi - (hi * (2 * m[i]! + m[i + 1]!)) / 3;
    const cc = m[i]!;
    const dd = (m[i + 1]! - m[i]!) / (3 * hi);
    // Horner's form: fewer multiplications and less rounding than expanding.
    out[k] = a + dx * (b + dx * (cc + dx * dd));
  }
  return out;
}

/**
 * Piecewise linear interpolation through `(x, y)`, evaluated at `xi`.
 *
 * Equivalent to numpy's `interp`, including clamping to the end values rather
 * than extrapolating beyond the data.
 *
 * Offered alongside the spline because the sensitivity work showed the choice
 * moves the final result by under half a millimetre — so this is a legitimate
 * option, not a degraded one, and having both lets the app show that.
 */
export function linearInterpolate(
  x: Float64Array,
  y: Float64Array,
  xi: Float64Array,
): Float64Array {
  assertInterpolable(x, y);
  const n = x.length;
  const first = x[0]!;
  const last = x[n - 1]!;

  const out = new Float64Array(xi.length);
  for (let k = 0; k < xi.length; k += 1) {
    const v = xi[k]!;
    if (v <= first) {
      out[k] = y[0]!;
      continue;
    }
    if (v >= last) {
      out[k] = y[n - 1]!;
      continue;
    }
    const i = intervalIndex(x, v);
    const t = (v - x[i]!) / (x[i + 1]! - x[i]!);
    out[k] = y[i]! + t * (y[i + 1]! - y[i]!);
  }
  return out;
}
