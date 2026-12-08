import test from 'node:test';
import assert from 'node:assert/strict';
import { frac, add, mul, div, cmp, str, parse, fromDouble, radix, piBracket, periodBracket, turnsBracket, timeBracket } from '../engine/rational-pi.js';

// π to 115 decimals (independent of this module); |π − P| < 10⁻¹¹⁵.
const PI_115 = '31415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679821480865132823';
const D = 10n ** BigInt(PI_115.length - 1), P = [BigInt(PI_115), D];
const piLo = add(P, [-1n, D]), piHi = add(P, [1n, D]);

test('Euler brackets: exact recurrence, enclosure of π, width below 2^(1−n)', () => {
  let t = [1n, 1n], L = [2n, 1n];
  for (let n = 0; n <= 300; n++) {
    if (n > 0) { t = mul(t, [BigInt(n), BigInt(2 * n + 1)]); L = add(L, mul([2n, 1n], t)); }
    const b = piBracket(n);
    assert.equal(str(b.lower), str(L));
    assert.equal(str(b.width), str(mul([4n, 1n], mul(t, [BigInt(n + 1), BigInt(2 * n + 3)]))));
    assert.equal(cmp(b.lower, piHi), -1, `L_${n} < π`);
    assert.equal(cmp(b.upper, piLo), 1, `U_${n} > π`);
    assert.equal(cmp(b.width, [2n, 2n ** BigInt(n)]), -1, `width_${n} < 2^(1−n)`);
    if (n > 0) assert.equal(cmp(piBracket(n).upper, piBracket(n - 1).upper), -1, 'upper bounds decrease');
  }
  assert.equal(str(piBracket(1).lower), '8/3');
  assert.equal(radix(piBracket(47).lower, 5, 12), '3.032322143033…'); // π = 3.03232214303343…₅
});

test('exact doubles', () => {
  assert.equal(str(fromDouble(0.1)), '3602879701896397/36028797018963968');
  assert.equal(str(fromDouble(1e-7)), '944473296573929/9444732965739290427392');
  assert.equal(str(fromDouble(-0.25)), '-1/4');
  assert.equal(str(fromDouble(1.5)), '3/2');
  assert.equal(str(fromDouble(0)), '0/1');
  assert.equal(fromDouble(5e-324)[1], 2n ** 1074n);
  assert.equal(str(fromDouble(Number.MAX_VALUE)), `${(2n ** 53n - 1n) * 2n ** 971n}/1`);
  for (let i = 0; i < 2000; i++) {
    const x = (Math.random() - 0.5) * 10 ** Math.floor(Math.random() * 40 - 20);
    const [p, q] = fromDouble(x);
    assert.ok((q & (q - 1n)) === 0n, 'denominator is a power of two');
    assert.equal(Number(p) / Number(q), x);
  }
});

test('certified clock conversions at the default ω = 2: one turn takes π', () => {
  const omega = frac(2n), T = periodBracket(omega, 47), pi = piBracket(47);
  assert.equal(str(T.lower), str(pi.lower));
  assert.equal(str(T.upper), str(pi.upper));
  const turns = turnsBracket(fromDouble(Math.PI), omega, 47);
  assert.equal(cmp(turns.lower, [1n, 1n]), -1);
  assert.equal(cmp(turns.upper, [1n, 1n]), 1);
  const tau = timeBracket(frac(3n), omega, 30);
  assert.equal(cmp(tau.lower, mul(frac(3n), piHi)), -1);
  assert.equal(cmp(tau.upper, mul(frac(3n), piLo)), 1);
  for (const w of ['1/3', '5', '47/125']) {
    const om = parse(w), b = periodBracket(om, 60);
    const twoPi = 2 * Math.PI / Number(om[0]) * Number(om[1]);
    assert.ok(Number(b.lower[0]) / Number(b.lower[1]) <= twoPi * (1 + 1e-15));
    assert.ok(Number(b.upper[0]) / Number(b.upper[1]) >= twoPi * (1 - 1e-15));
  }
  assert.throws(() => periodBracket(frac(0n)), /ω must be positive/);
  assert.throws(() => turnsBracket(frac(-1n), omega), /non-negative/);
});

test('fraction text and arithmetic', () => {
  assert.equal(str(parse('6/4')), '3/2');
  assert.throws(() => parse('6/4', { strict: true }), /not a reduced fraction/);
  assert.equal(str(div(frac(1n), frac(-3n))), '-1/3');
  assert.equal(radix(frac(1n, 3n), 5, 6), '0.131313…');
  assert.equal(radix(frac(47n, 125n), 5, 6), '0.142');
});

test('Math.PI is separated from π first at depth 51, the depth the Rational dial states', () => {
  const mp = fromDouble(Math.PI);
  assert.ok(cmp(piBracket(50).lower, mp) < 0);
  assert.ok(cmp(piBracket(51).lower, mp) > 0);
  assert.ok(cmp(mp, piHi) < 0 && cmp(mp, piLo) < 0, 'Math.PI lies below π');
});
