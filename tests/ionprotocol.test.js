// Trapped-ion protocol: node --test tests/ionprotocol.test.js
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { carrierChecks, predicted, ratioSigma, OMEGA } from '../engine/ionprotocol.js';

const c = carrierChecks();
const D = JSON.parse(readFileSync(new URL('../data/ion-protocol.json', import.meta.url)));

test('references: singlet(1,2) ⊗ |0⟩ is inside E47, |2,2,2⟩ is outside, product basis states average 47/125', () => {
  assert.ok(Math.abs(c.pA - 1) < 1e-12); assert.ok(Math.abs(c.pB) < 1e-12); assert.ok(Math.abs(c.pC - OMEGA) < 1e-12);
});
test('E47 is exactly C ≡ 6 (mod 24), and (1/12) Σ (iW)^k is its projector', () => {
  assert.deepEqual(c.selected, [6, 30]);
  for (const [C, w] of c.lcu) assert.ok(Math.abs(w - (C === 6 || C === 30 ? 1 : 0)) < 1e-12, `C = ${C}`);
  assert.ok(D.headline.lcu_residual < 1e-12); assert.ok(D.headline.casimir_from_exchange_residual < 1e-12);
});
test('R = 47/125 for any global depolarizing d and readout flip ε', () => {
  for (const d of [0, 0.1, 0.37, 0.8]) for (const e of [0, 0.02, 0.13, 0.4]) assert.ok(Math.abs(predicted(d, e).ratio - OMEGA) < 1e-12);
});
test('shot-noise formula matches the Monte Carlo in the committed data', () => {
  for (const m of D.headline.montecarlo) assert.ok(Math.abs(ratioSigma(m.depolarizing, m.flip, m.shots_per_reference) - m.delta_method_sd) < 1e-9);
});
test('simulation data: storage at 1 under exactly collective noise; gates compiled to < 1e-12', () => {
  for (const r of D.step2.filter(x => x.gradient === 0 && x.quadratic === 0)) assert.ok(r.ququint_M2_fidelity > 1 - 1e-9);
  for (const g of Object.values(D.step3.compiled_logical_gates)) assert.ok(g.logical_infidelity < 1e-12);
});
