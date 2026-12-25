// The carrier V2⊗V2⊗V2 as three d-shell orbital factors.
// V2 is the l = 2 representation, so its basis |m = 2 … −2⟩ is the five d orbitals Y₂ᵐ.
// Total-L sectors of the carrier are the term letters S … I; the S3 split of each multiplicity space,
// paired with spin by the Pauli principle, gives the terms of a d³ ion.
// E47 = ker (C − 6I)(C − 30I) is the D and H sectors: the ²D terms and the ²H term.

import { CollectiveRegister } from './collective.js';

export const LETTERS = 'SPDFGHI';
const M_OF = [2, 1, 0, -1, -2];

// permutation of the three factors acting on a 125-vector: (Pv)[s] = v[p⁻¹ s]
function permute(v, p) {
  const out = new Float64Array(125);
  for (let a = 0; a < 5; a++) for (let b = 0; b < 5; b++) for (let c = 0; c < 5; c++) {
    const t = [a, b, c], s = [t[p[0]], t[p[1]], t[p[2]]];
    out[s[0] * 25 + s[1] * 5 + s[2]] += v[a * 25 + b * 5 + c];
  }
  return out;
}
const S3 = [[0, 1, 2, 1], [1, 0, 2, -1], [2, 1, 0, -1], [0, 2, 1, -1], [1, 2, 0, 1], [2, 0, 1, 1]];   // [p, sign]
const dot = (x, y) => { let s = 0; for (let i = 0; i < x.length; i++) s += x[i] * y[i]; return s; };

function gramSchmidt(vs, tol = 1e-8) {
  const out = [];
  for (let v of vs) {
    v = Float64Array.from(v);
    for (let pass = 0; pass < 2; pass++) for (const u of out) { const d = dot(u, v); for (let i = 0; i < 125; i++) v[i] -= d * u[i]; }
    const n = Math.sqrt(dot(v, v)); if (n > tol) out.push(v.map(x => x / n));
  }
  return out;
}

export class OrbitalCarrier {
  constructor(reg = null) {
    this.reg = reg || new CollectiveRegister();
    this.Jm = this.reg.car.Jm;
    this.split = {}; this.blocks = {};
    for (let L = 0; L <= 6; L++) {
      const hw = this.reg.sector[L].map(col => col[0]);       // highest weights |α, M = L⟩
      // characters on the multiplicity space
      let cT = 0, cR = 0; for (const v of hw) { cT += dot(v, permute(v, [1, 0, 2])); cR += dot(v, permute(v, [1, 2, 0])); }
      const r0 = x => Math.round(x) || 0, m = hw.length, sym = r0((m + 3 * cT + 2 * cR) / 6), anti = r0((m - 3 * cT + 2 * cR) / 6), mixed = r0((2 * m - 2 * cR) / 6);
      this.split[LETTERS[L]] = { multiplicity: m, symmetric: sym, mixed, antisymmetric: anti };
      // S3-isotypic highest weights: symmetric, antisymmetric, and the rest (mixed)
      const proj = (v, kind) => { const out = new Float64Array(125); for (const [a, b, c, sg] of S3) { const w = permute(v, [a, b, c]), s = kind === 'sym' ? 1 : sg; for (let i = 0; i < 125; i++) out[i] += s * w[i] / 6; } return out; };
      const symV = gramSchmidt(hw.map(v => proj(v, 'sym'))), antiV = gramSchmidt(hw.map(v => proj(v, 'anti')));
      const mixV = gramSchmidt(hw.map(v => { const a = proj(v, 'sym'), b = proj(v, 'anti'); return v.map((x, i) => x - a[i] - b[i]); }));
      this.blocks[LETTERS[L]] = { symmetric: symV, mixed: mixV, antisymmetric: antiV };
    }
  }
  // the d³ term list the Pauli principle leaves: antisymmetric orbital ↔ S = 3/2, mixed ↔ S = 1/2, symmetric forbidden
  pauliTerms() {
    const t = [];
    for (const [L, s] of Object.entries(this.split)) { for (let k = 0; k < s.antisymmetric; k++) t.push('⁴' + L); for (let k = 0; k < s.mixed; k++) t.push('²' + L); }
    return t;
  }
  // lower a highest weight |α, L⟩ to |α, M⟩
  lower(v, L, M) {
    let x = v;
    for (let s = 0; s < L - M; s++) { const y = new Float64Array(125); for (let i = 0; i < 125; i++) { let t = 0; for (let j = 0; j < 125; j++) t += this.Jm.a[i * 125 + j] * x[j]; y[i] = t; } const n = Math.sqrt(dot(y, y)); x = y.map(z => z / n); }
    return x;
  }
  // states of one block at |M|, as real vectors; real = true combines M and −M into a cosine-type real form
  states(L, kind, M, real = true) {
    const Lv = LETTERS.indexOf(L), hw = this.blocks[L][kind];
    return hw.map(v => {
      const p = this.lower(v, Lv, M);
      if (!real || M === 0) return p;
      const q = this.lower(v, Lv, -M), s = (M % 2 ? -1 : 1) / Math.SQRT2;   // (|M⟩ + (−1)^M |−M⟩)/√2
      return p.map((x, i) => x / Math.SQRT2 + s * q[i]);
    });
  }
  inE47(L) { return L === 'D' || L === 'H'; }
}

// one-body density matrix of a real carrier vector, averaged over the three factors (5×5, trace 1)
export function oneBody(v) {
  const r = new Float64Array(25);
  for (let n = 0; n < 125; n++) {
    const d = [Math.floor(n / 25), Math.floor(n / 5) % 5, n % 5];
    for (let slot = 0; slot < 3; slot++) for (let k = 0; k < 5; k++) {
      const e = d.slice(); e[slot] = k; r[d[slot] * 5 + k] += v[n] * v[e[0] * 25 + e[1] * 5 + e[2]] / 3;
    }
  }
  return r;
}
export function blockDensity(vs) { const r = new Float64Array(25); for (const v of vs) { const o = oneBody(v); for (let k = 0; k < 25; k++) r[k] += o[k] / vs.length; } return r; }

// Y₂ᵐ (Condon–Shortley), returned as [re, im] in the order m = 2, 1, 0, −1, −2
export function Y2(theta, phi) {
  const c = Math.cos(theta), s = Math.sin(theta), k0 = Math.sqrt(5 / (16 * Math.PI)), k1 = Math.sqrt(15 / (8 * Math.PI)), k2 = Math.sqrt(15 / (32 * Math.PI));
  return [[k2 * s * s * Math.cos(2 * phi), k2 * s * s * Math.sin(2 * phi)], [-k1 * s * c * Math.cos(phi), -k1 * s * c * Math.sin(phi)], [k0 * (3 * c * c - 1), 0],
    [k1 * s * c * Math.cos(phi), -k1 * s * c * Math.sin(phi)], [k2 * s * s * Math.cos(2 * phi), -k2 * s * s * Math.sin(2 * phi)]];
}
// angular density ρ(Ω) = Σ ρ_mm' Y_m Y_m'* (real symmetric ρ)
export function density(r, theta, phi) {
  const y = Y2(theta, phi); let s = 0;
  for (let a = 0; a < 5; a++) for (let b = 0; b < 5; b++) if (r[a * 5 + b]) s += r[a * 5 + b] * (y[a][0] * y[b][0] + y[a][1] * y[b][1]);
  return s;
}
export function integrate(r, n = 120) {
  let s = 0; for (let i = 0; i < n; i++) { const th = (i + 0.5) * Math.PI / n; for (let j = 0; j < 2 * n; j++) { const ph = (j + 0.5) * Math.PI / n; s += density(r, th, ph) * Math.sin(th); } }
  return s * (Math.PI / n) ** 2;
}

// direct real-function densities for the reference orbitals (normalised so ∫ρ dΩ = 1)
export function referenceDensity(name, theta, phi) {
  const c = Math.cos(theta), s = Math.sin(theta), x = s * Math.cos(phi), y = s * Math.sin(phi), z = c;
  const k = Math.sqrt(15 / (4 * Math.PI)), k0 = Math.sqrt(5 / (16 * Math.PI));
  const f = { 'd_z²': k0 * (3 * z * z - 1), 'd_xz': k * x * z, 'd_yz': k * y * z, 'd_xy': k * x * y, 'd_x²−y²': (k / 2) * (x * x - y * y) }[name];
  return f * f;
}
