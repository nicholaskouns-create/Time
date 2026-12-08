// Exact rational π and certified clock conversions.
//
// π enters the Quantum Clock through its period: the hand turns at angular
// frequency ω, so one turn takes T = 2π/ω (exactly π at the default ω = 2).
// This module never approximates π by a float. It uses Euler's series
//   π = 2 Σ tₖ,  t₀ = 1,  tₖ₊₁ = tₖ·(k+1)/(2k+3)   (tₖ = k!/(2k+1)!!)
// whose partial sums give the nested brackets Lₙ < π < Uₙ = Lₙ + 4tₙ₊₁,
// with Uₙ − Lₙ < 2^(1−n). Lean and Coq proofs of the rational half:
// E47-Kartekeya website/interfaces/city-edge/brouncker/advantage/QuinaryPi.{lean,v}.
// Every value here is a reduced fraction [p, q] of BigInts with q > 0.

const ZERO = [0n, 1n], ONE = [1n, 1n], TWO = [2n, 1n];

function gcd(a, b) {
  if (a < 0n) a = -a;
  if (b < 0n) b = -b;
  while (b) [a, b] = [b, a % b];
  return a;
}

export function frac(p, q = 1n) {
  p = BigInt(p); q = BigInt(q);
  if (q === 0n) throw RangeError('zero denominator');
  if (q < 0n) { p = -p; q = -q; }
  const g = gcd(p, q) || 1n;
  return [p / g, q / g];
}

export const add = ([a, b], [c, d]) => frac(a * d + c * b, b * d);
export const sub = ([a, b], [c, d]) => frac(a * d - c * b, b * d);
export const mul = ([a, b], [c, d]) => frac(a * c, b * d);
export function div([a, b], [c, d]) {
  if (c === 0n) throw RangeError('division by zero');
  return frac(a * d, b * c);
}
export function cmp([a, b], [c, d]) {
  const x = a * d - c * b;
  return x < 0n ? -1 : x > 0n ? 1 : 0;
}
export const str = ([p, q]) => `${p}/${q}`;

/** Parse "p/q" or an integer; with strict, the text must already be the reduced form. */
export function parse(text, { strict = false } = {}) {
  const m = /^(-?\d+)(?:\/(\d+))?$/.exec(String(text).trim());
  if (!m) throw SyntaxError(`not a fraction: ${text}`);
  const f = frac(m[1], m[2] ?? 1n);
  if (strict && str(f) !== text) throw SyntaxError(`not a reduced fraction: ${text}`);
  return f;
}

/** The exact value of an IEEE-754 double: every finite double is p/2ᵏ. */
export function fromDouble(x) {
  if (typeof x !== 'number' || !Number.isFinite(x)) throw RangeError('finite number required');
  if (x === 0) return ZERO;
  const view = new DataView(new ArrayBuffer(8));
  view.setFloat64(0, x);
  const bits = view.getBigUint64(0);
  const sign = bits >> 63n ? -1n : 1n;
  const e = Number((bits >> 52n) & 0x7ffn);
  let m = bits & 0xfffffffffffffn, exp;
  if (e === 0) exp = -1074; else { m |= 1n << 52n; exp = e - 1075; }
  return exp >= 0 ? frac(sign * m * (1n << BigInt(exp))) : frac(sign * m, 1n << BigInt(-exp));
}

/** Positional expansion in base b with `digits` places, truncated toward zero; "…" marks a cut. */
export function radix([p, q], base = 10, digits = 30) {
  const B = BigInt(base), neg = p < 0n;
  if (neg) p = -p;
  const whole = p / q;
  let r = p % q, out = '';
  for (let i = 0; i < digits && r; i++) { r *= B; out += (r / q).toString(base); r %= q; }
  return (neg ? '−' : '') + whole.toString(base) + (out ? '.' + out : '') + (r ? '…' : '');
}

const cache = new Map();
/** Euler bracket at depth n: lower = Lₙ, upper = Uₙ, width = 4tₙ₊₁. */
export function piBracket(n = 47) {
  if (!Number.isSafeInteger(n) || n < 0 || n > 5000) throw RangeError('depth 0…5000');
  if (cache.has(n)) return cache.get(n);
  let t = ONE, L = TWO;
  for (let k = 1; k <= n; k++) { t = mul(t, [BigInt(k), BigInt(2 * k + 1)]); L = add(L, mul(TWO, t)); }
  const width = mul([4n, 1n], mul(t, [BigInt(n + 1), BigInt(2 * n + 3)]));
  const out = Object.freeze({ n, lower: L, upper: add(L, width), width });
  cache.set(n, out);
  return out;
}

function positive(x, name) {
  if (cmp(x, ZERO) <= 0) throw RangeError(`${name} must be positive`);
}

/** Clock period T = 2π/ω for rational ω > 0: 2Lₙ/ω < T < 2Uₙ/ω. */
export function periodBracket(omega, n = 47) {
  positive(omega, 'ω');
  const { lower, upper } = piBracket(n);
  return { lower: div(mul(TWO, lower), omega), upper: div(mul(TWO, upper), omega) };
}

/** Hand position in turns after proper time τ ≥ 0: ωτ/(2Uₙ) ≤ ωτ/(2π) ≤ ωτ/(2Lₙ). */
export function turnsBracket(tau, omega, n = 47) {
  positive(omega, 'ω');
  if (cmp(tau, ZERO) < 0) throw RangeError('τ must be non-negative');
  const { lower, upper } = piBracket(n), wt = mul(omega, tau);
  return { lower: div(wt, mul(TWO, upper)), upper: div(wt, mul(TWO, lower)) };
}

/** Proper time for a hand position of `turns` ≥ 0: 2Lₙ·turns/ω ≤ τ ≤ 2Uₙ·turns/ω. */
export function timeBracket(turns, omega, n = 47) {
  positive(omega, 'ω');
  if (cmp(turns, ZERO) < 0) throw RangeError('turns must be non-negative');
  const { lower, upper } = piBracket(n);
  return { lower: div(mul(mul(TWO, lower), turns), omega), upper: div(mul(mul(TWO, upper), turns), omega) };
}
