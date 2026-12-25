// Orbital view of the carrier: node --test tests/orbitals.test.js
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { OrbitalCarrier, blockDensity, integrate, referenceDensity } from '../engine/orbitals.js';

const oc = new OrbitalCarrier();
const P = JSON.parse(readFileSync(new URL('../data/orbitals-parity.json', import.meta.url)));

test('S3 split of every multiplicity space matches the Python route', () => {
  for (const L of 'SPDFGHI') assert.deepEqual(oc.split[L], P.route1_carrier_S3[L]);
});
test('Pauli keeps the d³ term list: ⁴F ⁴P ²H ²G ²F ²D ²D ²P', () => {
  assert.deepEqual([...oc.pauliTerms()].sort(), ['²D', '²D', '²F', '²G', '²H', '²P', '⁴F', '⁴P'].sort());
});
test('E47 sectors: D = 1 symmetric + 2 mixed copies, H = 1 mixed copy', () => {
  assert.deepEqual(oc.split.D, { multiplicity: 5, symmetric: 1, mixed: 2, antisymmetric: 0 });
  assert.deepEqual(oc.split.H, { multiplicity: 2, symmetric: 0, mixed: 1, antisymmetric: 0 });
});
test('every term density is normalised: trace 1 exactly, ∫ρ dΩ = 1 by quadrature', () => {
  for (const [L, k, M] of [['H', 'mixed', 3], ['D', 'mixed', 1], ['D', 'symmetric', 2], ['F', 'antisymmetric', 0], ['G', 'mixed', 4]]) {
    const r = blockDensity(oc.states(L, k, M, true)); const tr = [0, 6, 12, 18, 24].reduce((s, i) => s + r[i], 0);
    assert.ok(Math.abs(tr - 1) < 1e-12, `${L} trace ${tr}`); assert.ok(Math.abs(integrate(r, 100) - 1) < 2e-4, `${L} integral`);
  }
});
test('reference d orbitals integrate to 1', () => {
  for (const n of ['d_z²', 'd_xz', 'd_yz', 'd_xy', 'd_x²−y²']) {
    let s = 0; const N = 120; for (let i = 0; i < N; i++) { const t = (i + 0.5) * Math.PI / N; for (let j = 0; j < 2 * N; j++) s += referenceDensity(n, t, (j + 0.5) * Math.PI / N) * Math.sin(t); }
    assert.ok(Math.abs(s * (Math.PI / N) ** 2 - 1) < 5e-4, n);
  }
});
test('committed parity file: all three routes pass', () => { assert.equal(P.pass, true); for (const [k, v] of Object.entries(P.checks)) assert.equal(v, true, k); });
