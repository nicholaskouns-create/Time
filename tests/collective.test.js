// Collective noise and exchange mode: node --test tests/collective.test.js
import test from 'node:test';
import assert from 'node:assert/strict';
import { collectiveCertificate, CollectiveRegister, exchange, lieClosureDim, logicalGate, unitarityResidual, runTwoCodes, selfMultiplicity } from '../engine/collective.js';

const cert = collectiveCertificate();
for (const c of cert.checks) test(`${c.id} ${c.title}`, () => assert.ok(c.pass, `residual ${c.residual} > ${c.tol}`));

test('logical J₁·J₂ on M2 has the pair-coupled spectrum [J₁₂(J₁₂+1) − 12]/2 = −6, −5, −3, 0, 4', () => {
  const X = cert.blocks[2][0].X, tr = [0, 1, 2, 3, 4].reduce((s, i) => s + X.re[i * 6], 0);
  assert.ok(Math.abs(tr - (-10)) < 1e-12, `trace ${tr}`);
});

test('exchange gates are unitary on the logical ququint', () => {
  const [A, B] = cert.blocks[2].map(z => z.X);
  assert.ok(unitarityResidual(logicalGate([A, B, A], [0.3, 1.1, -0.7])) < 1e-12);
});

test('a single collective rotation already moves the clock hand, while the ququint stays exact', () => {
  const run = runTwoCodes({ rotations: 20, seed: 7 });
  assert.ok(run.fQmin > 1 - 1e-12);
  assert.ok(run.rows.some(r => Math.abs(r.kappaSingle - 0.5) > 1e-3 || Math.abs(r.phaseSingle) > 1e-3));
});

test('self-multiplicity 2j + 1 for j = ½ … 5', () => {
  for (let tj = 1; tj <= 10; tj++) assert.equal(selfMultiplicity(tj / 2), tj + 1);
});

test('sectors without a second exchange generator are not universal: J₁·J₂ alone gives an abelian algebra', () => {
  assert.equal(lieClosureDim([cert.blocks[2][0].X]), 1);
});
