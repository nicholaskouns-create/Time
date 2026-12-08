import test from 'node:test';
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { issue, check, issueExact, checkExact, keys } from '../security/e47-signed-tick.mjs';

const args = { repository: 'owner/repo', commit: 'abc', run: '42', action: 'deploy' };

test('v2 exact receipt: round trip, replay, tamper and scope', () => {
  const { privateKey, publicKey } = keys();
  const receipt = issueExact({ ...args, privateKey, coordinateDt: 0.1 });
  assert.equal(receipt.schema, 'e47-signed-tick-v2');
  for (const k of ['tau', 'coordinate_t', 'phase_time', 'lapse']) assert.match(receipt[k], /^-?\d+\/\d+$/);
  const seen = new Set();
  assert.equal(checkExact(receipt, { ...args, publicKey, seen }), true);
  assert.throws(() => checkExact(receipt, { ...args, publicKey, seen }), /replay/);
  assert.throws(() => checkExact({ ...receipt, tau: '999/1' }, { ...args, publicKey }), /signature invalid/);
  assert.throws(() => checkExact({ ...receipt, tau: '2/4' }, { ...args, publicKey }), /invalid clock receipt encoding/);
  assert.throws(() => checkExact({ ...receipt, tau: 0.5 }, { ...args, publicKey }), /invalid clock receipt encoding/);
  assert.throws(() => checkExact(receipt, { ...args, commit: 'other', publicKey }), /scope mismatch/);
  assert.throws(() => issueExact({ ...args, action: 'déployer', privateKey }), /invalid clock receipt encoding/);
});

test('v1 and v2 stay separate schemas', () => {
  const { privateKey, publicKey } = keys();
  assert.throws(() => check(issueExact({ ...args, privateKey }), { ...args, publicKey }), /scope mismatch/);
  assert.throws(() => checkExact(issue({ ...args, privateKey }), { ...args, publicKey }), /scope mismatch/);
});

test('a Python verifier reproduces every v2 digest, including dt = 1e-7', () => {
  const { privateKey } = keys();
  const receipts = [1, 1e-3, 0.5, 10, 100, 1e-7].map((coordinateDt) => issueExact({ ...args, privateKey, coordinateDt }));
  const py = String.raw`
import hashlib, json, sys
from fractions import Fraction
for r in json.load(sys.stdin):
    body = {k: v for k, v in r.items() if k not in ('digest', 'signature')}
    canon = json.dumps(body, sort_keys=True, separators=(',', ':'), ensure_ascii=False).encode()
    assert hashlib.sha256(canon).hexdigest() == r['digest'], r['coordinate_t']
    for k in ('tau', 'coordinate_t', 'phase_time', 'lapse'):
        f = Fraction(r[k]); assert f'{f.numerator}/{f.denominator}' == r[k]
print(len(json.loads(sys.argv[1]) if len(sys.argv) > 1 else []) or 'ok')
`;
  const out = execFileSync('python3', ['-c', py], { input: JSON.stringify(receipts) }).toString().trim();
  assert.equal(out, 'ok');
  assert.equal(receipts.at(-1).coordinate_t, '944473296573929/9444732965739290427392');
});
