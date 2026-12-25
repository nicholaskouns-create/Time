// The three-ion E47 protocol: reference states, the exchange-built measurement of P47,
// and the self-calibrating estimator of Ω_c = 47/125 that a lab reports.
//
//   E47 = { C ≡ 6 (mod 24) }: W = exp(−iπC/12) has eigenvalue −i exactly on E47,
//   so P47 = (1/12) Σ_{k=0}^{11} (iW)^k, and C = 18 + 2(J₁·J₂ + J₂·J₃ + J₁·J₃) is built from exchange.
//   Reference A = singlet(ions 1, 2) ⊗ |m = 0⟩ (p = 1), reference B = |2, 2, 2⟩ (p = 0),
//   reference C = a uniformly random product basis state |m₁ m₂ m₃⟩ (mean p = 47/125).
//   R = (p_C − p_B) / (p_A − p_B) = 47/125 for any global depolarizing d and readout flip ε.

import { Carrier } from './carrier.js';

export const OMEGA = 47 / 125;
const M_ = [2, 1, 0, -1, -2];

export function carrierChecks(car = new Carrier()) {
  const spec = [...new Set(car.labels)].sort((a, b) => a - b);
  const mod24 = spec.map(c => [c, c % 24]);
  const selected = spec.filter(c => c % 24 === 6);
  // the eigenvalue of W = e^{−iπC/12} on each sector, and the LCU weight (1/12) Σ (i e^{−iπC/12})^k
  const lcu = spec.map(c => { let re = 0, im = 0; for (let k = 0; k < 12; k++) { const th = k * (Math.PI / 2 - Math.PI * c / 12); re += Math.cos(th); im += Math.sin(th); } return [c, Math.hypot(re, im) / 12]; });
  // projector weight of a real vector: Σ over E47 eigenvectors of (v·e)²
  const cols = car.labels.map((l, k) => (l === 6 || l === 30) ? k : -1).filter(k => k >= 0);
  const pOf = v => cols.reduce((s, k) => { let d = 0; for (let r = 0; r < 125; r++) d += car.evecs.a[r * 125 + k] * v[r]; return s + d * d; }, 0);
  const A = new Float64Array(125), B = new Float64Array(125);
  for (let a = 0; a < 5; a++) { const b = M_.indexOf(-M_[a]); A[a * 25 + b * 5 + 2] = (-1) ** (2 - M_[a]) / Math.sqrt(5); }
  B[0] = 1;
  let diag = 0; for (let n = 0; n < 125; n++) { const e = new Float64Array(125); e[n] = 1; diag += pOf(e); }
  return { spec, mod24, selected, lcu, pA: pOf(A), pB: pOf(B), pC: diag / 125 };
}

// what a lab measures, given global depolarizing d (state preparation and gates) and a symmetric outcome flip ε (readout)
export function predicted(d = 0, eps = 0) {
  const m = p => eps + (1 - 2 * eps) * p;
  const pA = m((1 - d) + d * OMEGA), pB = m(d * OMEGA), pC = m(OMEGA);
  return { pA, pB, pC, contrast: pA - pB, ratio: (pC - pB) / (pA - pB) };
}

// standard deviation of the ratio from N shots on each reference (delta method)
export function ratioSigma(d, eps, N) {
  const { pA: a, pB: b, pC: c } = predicted(d, eps), den = a - b;
  const v = p => p * (1 - p) / N;
  return Math.sqrt(v(c) / den ** 2 + ((c - a) / den ** 2) ** 2 * v(b) + ((c - b) / den ** 2) ** 2 * v(a));
}
export function shotsFor(target, d, eps) { const s1 = ratioSigma(d, eps, 1); return Math.ceil((s1 / target) ** 2); }
