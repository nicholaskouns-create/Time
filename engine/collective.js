// Collective noise and exchange on the E47 carrier V2⊗V2⊗V2.
//
// Two codes live on the same carrier:
//   · the protected ququint: the J = 2 multiplicity space M2 ≅ C^5 (and the J = 5 qubit M5 ≅ C^2),
//     a noiseless subsystem for collective rotations U = u⊗u⊗u;
//   · the clock qubit: the coherence between one state in C = 6 and one in C = 30,
//     exact under the clock's leak and recovery, but not invariant under collective rotations.
// Exchange J_a·J_b commutes with every collective rotation and generates all of u(5) on M2 and u(2) on M5.
// No dependencies beyond the clock's own engine.

import { Carrier, M_SINGLE } from './carrier.js';
import { rmat, rmul, radd, rtrans, rmaxabs, rsymEig, cmat, cexpm } from './linalg.js';
import { ClockMemoryNode } from './node.js';

export const SECTORS = [2, 5];                  // J = 2 (C = 6) and J = 5 (C = 30)

// ---------- small complex helpers (vectors {re, im}, k×k matrices {k, re, im}) ----------
const cv = n => ({ re: new Float64Array(n), im: new Float64Array(n) });
const cm = k => ({ k, re: new Float64Array(k * k), im: new Float64Array(k * k) });
function cmmul(A, B) { const k = A.k, C = cm(k); for (let i = 0; i < k; i++) for (let l = 0; l < k; l++) { const ar = A.re[i * k + l], ai = A.im[i * k + l]; if (!ar && !ai) continue; for (let j = 0; j < k; j++) { const br = B.re[l * k + j], bi = B.im[l * k + j]; C.re[i * k + j] += ar * br - ai * bi; C.im[i * k + j] += ar * bi + ai * br; } } return C; }
const comm = (A, B) => { const X = cmmul(A, B), Y = cmmul(B, A); for (let t = 0; t < X.re.length; t++) { X.re[t] -= Y.re[t]; X.im[t] -= Y.im[t]; } return X; };
const vdot = (x, y) => { let r = 0, i = 0; for (let t = 0; t < x.re.length; t++) { r += x.re[t] * y.re[t] + x.im[t] * y.im[t]; i += x.re[t] * y.im[t] - x.im[t] * y.re[t]; } return [r, i]; }; // ⟨x|y⟩
const vnorm = x => Math.sqrt(vdot(x, x)[0]);

// deterministic generator (mulberry32) and Gaussian draws
export function rng(seed = 47125) { let a = seed >>> 0; return () => { a = (a + 0x6D2B79F5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
const gauss = r => Math.sqrt(-2 * Math.log(1 - r())) * Math.cos(2 * Math.PI * r());
export function randomState(k, r) { const v = cv(k); for (let t = 0; t < k; t++) { v.re[t] = gauss(r); v.im[t] = gauss(r); } const n = vnorm(v); for (let t = 0; t < k; t++) { v.re[t] /= n; v.im[t] /= n; } return v; }

// ---------- single spin-2 operators (descending m) ----------
function spin2() {
  const Jp = new Float64Array(25), Jz = new Float64Array(25);
  for (let i = 0; i < 4; i++) { const mm = M_SINGLE[i + 1]; Jp[i * 5 + i + 1] = Math.sqrt(6 - mm * (mm + 1)); }
  for (let i = 0; i < 5; i++) Jz[i * 5 + i] = M_SINGLE[i];
  const Jx = cmat(5), Jy = cmat(5), Jzc = cmat(5);
  for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) {
    const p = Jp[i * 5 + j], m = Jp[j * 5 + i];      // (J+)_{ij}, (J−)_{ij}
    Jx.re[i * 5 + j] = (p + m) / 2; Jy.im[i * 5 + j] = -(p - m) / 2; Jzc.re[i * 5 + j] = Jz[i * 5 + j];
  }
  return { Jp, Jz, Jx, Jy, Jzc };
}
const S2 = spin2();

// Haar-random SU(2) element in the spin-2 irrep: unit quaternion → axis n, angle θ = 2 acos q0
export function randomRotation(r) {
  const q = [gauss(r), gauss(r), gauss(r), gauss(r)], nq = Math.hypot(...q); for (let t = 0; t < 4; t++) q[t] /= nq;
  const th = 2 * Math.acos(Math.max(-1, Math.min(1, q[0]))), s = Math.hypot(q[1], q[2], q[3]) || 1;
  return rotation([q[1] / s, q[2] / s, q[3] / s], th);
}
export function rotation(n, theta) { // u = exp(−iθ n·j), 5×5
  const G = cmat(5);
  for (let t = 0; t < 25; t++) { const hr = n[0] * S2.Jx.re[t] + n[2] * S2.Jzc.re[t], hi = n[1] * S2.Jy.im[t]; G.re[t] = theta * hi; G.im[t] = -theta * hr; }
  const u = cexpm(G); return { k: 5, re: u.re, im: u.im };
}
// U = u⊗u⊗u applied to a 125-vector without forming the 125×125 matrix
export function applyCollective(u, v) {
  let x = { re: v.re.slice(), im: v.im.slice() };
  for (let slot = 0; slot < 3; slot++) {
    const y = cv(125), stride = [25, 5, 1][slot];
    for (let n = 0; n < 125; n++) {
      const d = slot === 0 ? Math.floor(n / 25) : slot === 1 ? Math.floor(n / 5) % 5 : n % 5, base = n - d * stride;
      let r = 0, i = 0;
      for (let k = 0; k < 5; k++) { const ur = u.re[d * 5 + k], ui = u.im[d * 5 + k], xr = x.re[base + k * stride], xi = x.im[base + k * stride]; r += ur * xr - ui * xi; i += ur * xi + ui * xr; }
      y.re[n] = r; y.im[n] = i;
    }
    x = y;
  }
  return x;
}

// ---------- carrier operators ----------
function embed(A25, slot) { // real 5×5 on factor `slot` → real 125×125
  const out = rmat(125);
  for (let r = 0; r < 125; r++) {
    const d = [Math.floor(r / 25), Math.floor(r / 5) % 5, r % 5];
    for (let k = 0; k < 5; k++) { const v = A25[d[slot] * 5 + k]; if (!v) continue; const e = d.slice(); e[slot] = k; out.a[r * 125 + e[0] * 25 + e[1] * 5 + e[2]] += v; }
  }
  return out;
}
const Jm25 = (() => { const m = new Float64Array(25); for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) m[i * 5 + j] = S2.Jp[j * 5 + i]; return m; })();
// exchange J_a·J_b = (J+_a J−_b + J−_a J+_b)/2 + Jz_a Jz_b : real symmetric 125×125
export function exchange(a, b) {
  const Pa = embed(S2.Jp, a), Ma = embed(Jm25, a), Za = embed(S2.Jz, a), Pb = embed(S2.Jp, b), Mb = embed(Jm25, b), Zb = embed(S2.Jz, b);
  return radd(radd(rmul(Za, Zb), rmul(Pa, Mb), 0.5), rmul(Ma, Pb), 0.5);
}

// ---------- the collective-noise model on one carrier ----------
export class CollectiveRegister {
  constructor(car = null) {
    this.car = car || new Carrier();
    const car_ = this.car, Mof = k => { let best = 0, s = 0; for (let r = 0; r < 125; r++) { const x = Math.abs(car_.evecs.a[r * 125 + k]); if (x > best) { best = x; s = r; } } return [2 - Math.floor(s / 25), 2 - Math.floor(s / 5) % 5, 2 - s % 5].reduce((p, q) => p + q, 0); };
    this.sector = {}; this.mult = {};
    for (let J = 0; J <= 6; J++) {
      const lam = J * (J + 1), hw = [];
      car_.labels.forEach((l, k) => { if (l === lam && Mof(k) === J) hw.push(Float64Array.from({ length: 125 }, (_, r) => car_.evecs.a[r * 125 + k])); });
      // |α, M⟩ by lowering the highest weights (real Condon–Shortley phases)
      this.sector[J] = hw.map(v => { const col = [v]; let x = v; for (let s = 0; s < 2 * J; s++) { const y = new Float64Array(125); for (let i = 0; i < 125; i++) { let t = 0; for (let j = 0; j < 125; j++) t += car_.Jm.a[i * 125 + j] * x[j]; y[i] = t; } const n = Math.hypot(...y); x = y.map(z => z / n); col.push(x); } return col; });
      this.mult[J] = hw.length;
    }
  }
  // logical ψ (m_J) ⊗ gauge τ (2J+1) → carrier vector
  encode(J, psi, tau) {
    const v = cv(125), S = this.sector[J];
    S.forEach((col, a) => col.forEach((e, M) => {
      const cr = psi.re[a] * tau.re[M] - psi.im[a] * tau.im[M], ci = psi.re[a] * tau.im[M] + psi.im[a] * tau.re[M];
      for (let r = 0; r < 125; r++) { v.re[r] += cr * e[r]; v.im[r] += ci * e[r]; }
    }));
    return v;
  }
  // reduced logical density matrix on M_J (trace over the gauge factor R_J)
  decode(J, v) {
    const S = this.sector[J], k = S.length, d = 2 * J + 1, c = S.map(col => col.map(e => { let r = 0, i = 0; for (let t = 0; t < 125; t++) { r += e[t] * v.re[t]; i += e[t] * v.im[t]; } return [r, i]; }));
    const rho = cm(k);
    for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) for (let M = 0; M < d; M++) { const [ar, ai] = c[a][M], [br, bi] = c[b][M]; rho.re[a * k + b] += ar * br + ai * bi; rho.im[a * k + b] += ai * br - ar * bi; }
    return rho;
  }
  fidelity(J, psi, v) { const rho = this.decode(J, v), k = rho.k; let f = 0; for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) { const pr = psi.re[a], pi = psi.im[a], qr = psi.re[b], qi = psi.im[b], rr = rho.re[a * k + b], ri = rho.im[a * k + b]; f += (pr * rr + pi * ri) * qr - (pr * ri - pi * rr) * qi; } return f; }
  // action of a collective-invariant real operator on M_J: X_ab = ⟨α_a, M|O|α_b, M⟩, and how far O is from X ⊗ I_R
  logicalBlock(O, J) {
    const S = this.sector[J], k = S.length, d = 2 * J + 1, X = cm(k); let dev = 0;
    const me = (x, y) => { let s = 0; for (let i = 0; i < 125; i++) { if (!x[i]) continue; let t = 0; for (let j = 0; j < 125; j++) t += O.a[i * 125 + j] * y[j]; s += x[i] * t; } return s; };
    for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) X.re[a * k + b] = me(S[a][0], S[b][0]);
    for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) for (let M = 0; M < d; M++) for (let N = 0; N < d; N++) dev = Math.max(dev, Math.abs(me(S[a][M], S[b][N]) - (M === N ? X.re[a * k + b] : 0)));
    return { X, dev };
  }
  // ‖[O, J+]‖ and ‖[O, Jz]‖ (both zero ⇔ O commutes with every collective rotation)
  collectiveCommutator(O) { const c = A => rmaxabs(radd(rmul(O, A), rmul(A, O), -1)); return Math.max(c(this.car.Jp), c(this.car.Jz)); }
}

// real dimension of the Lie algebra generated by the anti-Hermitian matrices i·H_t (k×k complex)
export function lieClosureDim(Hs, tol = 1e-7) {
  const basis = [], ops = [];
  const vec = A => { const v = new Float64Array(2 * A.re.length); v.set(A.re); v.set(A.im, A.re.length); return v; };
  const add = A => {
    let v = vec(A), n0 = Math.hypot(...v); if (n0 < tol) return; v = v.map(x => x / n0);
    for (let pass = 0; pass < 2; pass++) for (const b of basis) { let d = 0; for (let t = 0; t < v.length; t++) d += b[t] * v[t]; for (let t = 0; t < v.length; t++) v[t] -= d * b[t]; }
    const n = Math.hypot(...v); if (n < tol) return;
    basis.push(v.map(x => x / n)); const s = 1 / n0; ops.push({ k: A.k, re: A.re.map(x => x * s), im: A.im.map(x => x * s) });
  };
  for (const H of Hs) add({ k: H.k, re: H.im.map(x => -x), im: H.re.slice() });   // i·H
  for (let a = 0; a < ops.length; a++) for (let b = 0; b < a; b++) add(comm(ops[a], ops[b]));
  return basis.length;
}

// exp(−i Σ t_s X_s) products on M_J, from real symmetric logical blocks
export function logicalGate(Xs, ts) {
  const k = Xs[0].k; let U = cm(k); for (let i = 0; i < k; i++) U.re[i * k + i] = 1;
  Xs.forEach((X, s) => { const G = cmat(k); for (let t = 0; t < k * k; t++) G.im[t] = -ts[s] * X.re[t]; const E = cexpm(G); U = cmmul({ k, re: E.re, im: E.im }, U); });
  return U;
}
export function unitarityResidual(U) { const k = U.k, D = cm(k); for (let i = 0; i < k; i++) for (let j = 0; j < k; j++) { let r = 0, im = 0; for (let l = 0; l < k; l++) { r += U.re[l * k + i] * U.re[l * k + j] + U.im[l * k + i] * U.im[l * k + j]; im += U.re[l * k + i] * U.im[l * k + j] - U.im[l * k + i] * U.re[l * k + j]; } D.re[i * k + j] = r - (i === j); D.im[i * k + j] = im; } return Math.max(...D.re.map(Math.abs), ...D.im.map(Math.abs)); }

// linear entropy after exp(−i t X⊗X) on two logical ququints prepared in ψ ⊗ φ (max 1 − 1/k)
export function entanglingEntropy(X, t, psi, phi) {
  const k = X.k, { values, vectors } = rsymEig({ n: k, m: k, a: X.re.slice() });
  const toEig = v => { const w = cv(k); for (let i = 0; i < k; i++) for (let r = 0; r < k; r++) { w.re[i] += vectors.a[r * k + i] * v.re[r]; w.im[i] += vectors.a[r * k + i] * v.im[r]; } return w; };
  const p = toEig(psi), q = toEig(phi), C = cm(k);
  for (let i = 0; i < k; i++) for (let j = 0; j < k; j++) { const ar = p.re[i] * q.re[j] - p.im[i] * q.im[j], ai = p.re[i] * q.im[j] + p.im[i] * q.re[j], th = -t * values[i] * values[j]; C.re[i * k + j] = ar * Math.cos(th) - ai * Math.sin(th); C.im[i * k + j] = ar * Math.sin(th) + ai * Math.cos(th); }
  // ρ_A = C C† (local basis changes do not alter its spectrum)
  const Ch = cm(k); for (let i = 0; i < k; i++) for (let j = 0; j < k; j++) { Ch.re[i * k + j] = C.re[j * k + i]; Ch.im[i * k + j] = -C.im[j * k + i]; }
  const R = cmmul(C, Ch); let p2 = 0; for (let t2 = 0; t2 < R.re.length; t2++) p2 += R.re[t2] ** 2 + R.im[t2] ** 2;
  return 1 - p2;
}

// multiplicity of spin j in V_j^{⊗3}, by Clebsch–Gordan counting (j may be half-integer)
export function selfMultiplicity(j) { let c = 0; for (let J1 = 0; J1 <= 2 * j + 1e-9; J1++) if (Math.abs(J1 - j) <= j + 1e-9 && j <= J1 + j + 1e-9) c++; return c; }

// ---------- one experiment: both codes under the same collective rotations ----------
export function runTwoCodes({ rotations = 200, seed = 47125, reg = null } = {}) {
  const R = reg || new CollectiveRegister(), r = rng(seed);
  const psi5 = randomState(5, r), tau5 = randomState(5, r), psi2 = randomState(2, r), tau11 = randomState(11, r);
  const vQ = R.encode(2, psi5, tau5), vB = R.encode(5, psi2, tau11);
  const node = new ClockMemoryNode(R.car), a = node.a, b = node.b, s = 1 / Math.sqrt(2);
  const vC = cv(125); for (let t = 0; t < 125; t++) vC.re[t] = s * (a[t] + b[t]);
  const kappa = v => { let br = 0, bi = 0, ar = 0, ai = 0; for (let t = 0; t < 125; t++) { br += b[t] * v.re[t]; bi += b[t] * v.im[t]; ar += a[t] * v.re[t]; ai += a[t] * v.im[t]; } return [br * ar + bi * ai, bi * ar - br * ai]; }; // ⟨b|v⟩⟨v|a⟩ = Tr(|a⟩⟨b|ρ)
  const k0 = kappa(vC), rows = []; let sr = 0, si = 0, fQmin = 1, fBmin = 1;
  for (let n = 1; n <= rotations; n++) {
    const u = randomRotation(r), wQ = applyCollective(u, vQ), wB = applyCollective(u, vB), wC = applyCollective(u, vC);
    const fQ = R.fidelity(2, psi5, wQ), fB = R.fidelity(5, psi2, wB), [kr, ki] = kappa(wC);
    sr += kr; si += ki; fQmin = Math.min(fQmin, fQ); fBmin = Math.min(fBmin, fB);
    rows.push({ n, fQ, fB, kappaSingle: Math.hypot(kr, ki), kappaAvg: Math.hypot(sr / n, si / n), phaseSingle: -Math.atan2(ki, kr) });
  }
  return { rows, kappa0: Math.hypot(...k0), fQmin, fBmin, final: rows[rows.length - 1] };
}

// ---------- certificate for this mode ----------
export function collectiveCertificate({ seed = 47125 } = {}) {
  const t0 = Date.now(), out = [], add = (id, title, residual, tol, extra = {}) => out.push({ id, title, residual, tol, pass: residual <= tol, ...extra });
  const reg = new CollectiveRegister();
  // Q1 multiplicities
  const js = [0.5, 1, 1.5, 2, 2.5, 3];
  add('Q1', 'Self-multiplicity: spin j appears 2j + 1 times in Vⱼ⊗³ (j = ½ … 3), so M₂ ≅ ℂ⁵ is a copy of one physical ququint', Math.max(...js.map(j => Math.abs(selfMultiplicity(j) - (2 * j + 1)))), 0);
  add('Q2', 'Sector bases: m₂ = 5, m₅ = 2, orthonormal |α, M⟩ built by lowering', (() => { let e = Math.abs(reg.mult[2] - 5) + Math.abs(reg.mult[5] - 2); for (const J of SECTORS) { const all = reg.sector[J].flat(); for (let x = 0; x < all.length; x++) for (let y = 0; y <= x; y++) { let d = 0; for (let t = 0; t < 125; t++) d += all[x][t] * all[y][t]; e = Math.max(e, Math.abs(d - (x === y))); } } return e; })(), 1e-12);
  // Q3–Q5 two codes under collective noise
  const run = runTwoCodes({ rotations: 400, seed, reg });
  add('Q3', 'Protected ququint in M₂: logical fidelity after 400 Haar-random collective rotations', 1 - run.fQmin, 1e-12, { value: run.fQmin });
  add('Q4', 'Protected qubit in M₅: logical fidelity after the same 400 rotations', 1 - run.fBmin, 1e-12, { value: run.fBmin });
  add('Q5', 'Clock hand under the same rotations: averaged coherence |⟨κ⟩| falls from ½ to the sampling floor (Schur: no intertwiner joins J = 2 to J = 5)', Math.max(0, run.final.kappaAvg - 3 / Math.sqrt(400)), 0, { value: run.final.kappaAvg, target: '≈ 0 (≤ 3/√N)' });
  // Q6 exchange commutes
  const X01 = exchange(0, 1), X12 = exchange(1, 2), X02 = exchange(0, 2);
  add('Q6', 'Exchange J₁·J₂, J₂·J₃, J₁·J₃ commutes with J+ and Jz of the carrier', Math.max(reg.collectiveCommutator(X01), reg.collectiveCommutator(X12), reg.collectiveCommutator(X02)), 1e-12);
  // Q7 exchange acts as X ⊗ I_R on each sector
  const B = {}; let dev = 0; for (const J of SECTORS) { B[J] = [reg.logicalBlock(X01, J), reg.logicalBlock(X12, J)]; dev = Math.max(dev, ...B[J].map(z => z.dev)); }
  add('Q7', 'On each protected sector exchange acts as X ⊗ I_R: it moves the logical state and never the gauge factor', dev, 1e-12);
  // Q8 universality
  const d2 = lieClosureDim([B[2][0].X, B[2][1].X]), d5 = lieClosureDim([B[5][0].X, B[5][1].X]);
  add('Q8', 'Exchange alone is universal: J₁·J₂ and J₂·J₃ generate u(5) on M₂ (25 of 25) and u(2) on M₅ (4 of 4)', Math.abs(d2 - 25) + Math.abs(d5 - 4), 0, { value: `${d2} · ${d5}` });
  // Q9 a physical exchange pulse commutes with a random collective rotation, on the state
  { const r = rng(seed + 1), u = randomRotation(r), v = reg.encode(2, randomState(5, r), randomState(5, r)), t = 0.37;
    const G = cmat(125); for (let k = 0; k < 125 * 125; k++) G.im[k] = -t * X01.a[k]; const E = cexpm(G);
    const ap = w => { const y = cv(125); for (let i = 0; i < 125; i++) { let r2 = 0, i2 = 0; for (let j = 0; j < 125; j++) { const er = E.re[i * 125 + j], ei = E.im[i * 125 + j]; r2 += er * w.re[j] - ei * w.im[j]; i2 += er * w.im[j] + ei * w.re[j]; } y.re[i] = r2; y.im[i] = i2; } return y; };
    const x1 = applyCollective(u, ap(v)), x2 = ap(applyCollective(u, v)); let m = 0; for (let k = 0; k < 125; k++) m = Math.max(m, Math.abs(x1.re[k] - x2.re[k]), Math.abs(x1.im[k] - x2.im[k]));
    add('Q9', 'A physical exchange pulse e^(−0.37 i J₁·J₂) and a random collective rotation commute on an encoded state', m, 1e-12); }
  // Q10 couplings that keep the protection, and the clock's couplings that do not
  const node = new ClockMemoryNode(reg.car), outer = (x, y, s = 1) => { const O = rmat(125); for (let i = 0; i < 125; i++) if (x[i]) for (let j = 0; j < 125; j++) O.a[i * 125 + j] += s * x[i] * y[j]; return O; };
  const sx = radd(outer(node.a, node.b), outer(node.b, node.a)), sz = radd(outer(node.a, node.a), outer(node.b, node.b), -1), leak = radd(outer(node.as, node.a), outer(node.a, node.as));
  const couplings = [
    { name: '(J₁·J₂)_A ⊗ (J₁·J₂)_B', commutator: reg.collectiveCommutator(X01), keeps: true },
    { name: '(J₂·J₃)_A ⊗ (J₂·J₃)_B', commutator: reg.collectiveCommutator(X12), keeps: true },
    { name: 'clock σˣ = |a⟩⟨b| + |b⟩⟨a| (in σ⁺σ⁻ + h.c.)', commutator: reg.collectiveCommutator(sx), keeps: false },
    { name: 'clock σᶻ = |a⟩⟨a| − |b⟩⟨b| (in Jzz Z Z)', commutator: reg.collectiveCommutator(sz), keeps: false },
    { name: 'clock leak |a′⟩⟨a| + h.c.', commutator: reg.collectiveCommutator(leak), keeps: false },
  ];
  add('Q10', 'Couplings between registers: products of exchange terms commute with U_A ⊗ U_B; the clock network\'s σ⁺σ⁻, ZZ and leak terms do not', Math.max(...couplings.map(c => c.keeps ? c.commutator : Math.max(0, 1e-3 - c.commutator))), 1e-12, { couplings });
  // Q11 the product coupling entangles two logical ququints
  { const r = rng(seed + 2), S = entanglingEntropy(B[2][0].X, 0.4, randomState(5, r), randomState(5, r));
    add('Q11', 'Logical coupling e^(−i t X⊗X), X = J₁·J₂ on M₂, entangles two protected ququints (linear entropy > 0, max 4/5)', S > 1e-3 ? 0 : 1, 0, { value: S }); }
  return { id: 'MC-QCLOCK-COLLECTIVE-20261225-001', checks: out, pass: out.every(c => c.pass), ms: Date.now() - t0, blocks: B };
}
