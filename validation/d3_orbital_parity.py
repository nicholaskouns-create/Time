#!/usr/bin/env python3
"""Three independent routes to the d³ term structure behind the E47 sectors.

Route 1 (carrier): V2⊗V2⊗V2 under SU(2) × S3. Each total-L multiplicity space splits into
         symmetric / mixed / antisymmetric S3 parts; Pauli pairs antisymmetric orbital parts with S = 3/2,
         mixed with S = 1/2, and forbids symmetric ones.
Route 2 (Fock space): three electrons in the ten 3d spin-orbitals, second quantized, 120 determinants.
         L², S², the Coulomb interaction from Slater integrals F⁰, F², F⁴, and Racah's pair operator for seniority.
Route 3 (experiment): NIST ASD level energies of V III (V²⁺, ground configuration 3d³), J-averaged per term,
         fitted with Racah's A, B, C through the Route 2 Hamiltonian.

Run: python validation/d3_orbital_parity.py [--out data/orbitals-parity.json]
Needs numpy and sympy.
"""
import argparse, itertools, json, math
import numpy as np
from sympy.physics.wigner import wigner_3j

LET = 'SPDFGHI'

# ---------------- Route 1: the carrier ----------------
def route1():
    m = np.arange(2, -3, -1); Jp = np.zeros((5, 5))
    for k in range(1, 5): Jp[k - 1, k] = math.sqrt(6 - m[k] * (m[k] + 1))
    Jz = np.diag(m).astype(float); I = np.eye(5)
    tot = lambda A: np.kron(np.kron(A, I), I) + np.kron(np.kron(I, A), I) + np.kron(np.kron(I, I), A)
    P, Z = tot(Jp), tot(Jz); C = Z @ Z + (P @ P.T + P.T @ P) / 2; E = np.eye(125)
    def perm(p):
        M = np.zeros((125, 125))
        for a, b, c in itertools.product(range(5), repeat=3):
            t = (a, b, c); s = tuple(t[p[i]] for i in range(3)); M[s[0] * 25 + s[1] * 5 + s[2], a * 25 + b * 5 + c] = 1
        return M
    T, R = perm((1, 0, 2)), perm((1, 2, 0))
    out = {}
    for L in range(7):
        A = np.vstack([Z - L * E, P, C - L * (L + 1) * E]); u, s, vt = np.linalg.svd(A); hw = vt[np.sum(s > 1e-9):].T
        mJ = hw.shape[1]; cT = np.trace(hw.T @ T @ hw); cR = np.trace(hw.T @ R @ hw)
        out[LET[L]] = {'multiplicity': mJ, 'symmetric': round((mJ + 3 * cT + 2 * cR) / 6), 'mixed': round((2 * mJ - 2 * cR) / 6), 'antisymmetric': round((mJ - 3 * cT + 2 * cR) / 6)}
    terms = []
    for L, d in out.items():
        terms += [f'4{L}'] * d['antisymmetric'] + [f'2{L}'] * d['mixed']
    return out, sorted(terms)

# ---------------- Route 2: second quantized 3d³ ----------------
ORB = [(ml, s) for ml in (2, 1, 0, -1, -2) for s in (1, -1)]   # (m_l, 2 m_s)
NO = len(ORB)
DETS = [c for c in itertools.combinations(range(NO), 3)]
IDX = {d: i for i, d in enumerate(DETS)}

def apply_ops(ops, det):
    """ops: list of (orbital, create?) applied right to left; returns (sign, det) or None"""
    occ = list(det); sign = 1
    for o, cre in reversed(ops):
        if cre:
            if o in occ: return None
            pos = sum(1 for x in occ if x < o); sign *= (-1) ** pos; occ.append(o); occ.sort()
        else:
            if o not in occ: return None
            pos = sum(1 for x in occ if x < o); sign *= (-1) ** pos; occ.remove(o)
    return sign, tuple(occ)

def one_body(coef):  # coef[(p, q)] -> matrix of Σ coef a†_p a_q
    M = np.zeros((len(DETS), len(DETS)))
    for (p, q), c in coef.items():
        for j, d in enumerate(DETS):
            r = apply_ops([(p, True), (q, False)], d)
            if r: M[IDX[r[1]], j] += c * r[0]
    return M

def ck(k, m1, m2):  # c^k(2 m1, 2 m2)
    return float((-1) ** m1 * 5 * wigner_3j(2, k, 2, 0, 0, 0) * wigner_3j(2, k, 2, -m1, m1 - m2, m2))

def coulomb(F):
    """H = ½ Σ ⟨ij|V|kl⟩ a†_i a†_j a_l a_k with ⟨ab|V|cd⟩ = δ(σa,σc)δ(σb,σd) Σ_k c^k(a,c) c^k(d,b) F^k"""
    H = np.zeros((len(DETS), len(DETS)))
    for i, j, k, l in itertools.product(range(NO), repeat=4):
        (ma, sa), (mb, sb), (mc, sc), (md, sd) = ORB[i], ORB[j], ORB[k], ORB[l]
        if sa != sc or sb != sd or ma + mb != mc + md: continue
        v = sum(ck(kk, ma, mc) * ck(kk, md, mb) * F[kk] for kk in (0, 2, 4))
        if abs(v) < 1e-15: continue
        for c, d in enumerate(DETS):
            r = apply_ops([(i, True), (j, True), (l, False), (k, False)], d)
            if r: H[IDX[r[1]], c] += 0.5 * v * r[0]
    return H

def angular():
    Lz = np.diag([sum(ORB[o][0] for o in d) for d in DETS]).astype(float)
    Sz = np.diag([sum(ORB[o][1] for o in d) / 2 for d in DETS])
    lp = {}; sp = {}
    for a, (ml, s) in enumerate(ORB):
        if ml < 2: lp[(ORB.index((ml + 1, s)), a)] = math.sqrt(6 - ml * (ml + 1))
        if s == -1: sp[(ORB.index((ml, 1)), a)] = 1.0
    Lp, Sp = one_body(lp), one_body(sp)
    L2 = Lp.T @ Lp + Lz @ Lz + Lz; S2 = Sp.T @ Sp + Sz @ Sz + Sz
    # pair annihilation P = Σ_m (−1)^m a_{−m↓} a_{m↑} maps n = 3 to n = 1 (10 states); P†P on n = 3 is zero exactly for seniority 3
    Pm = np.zeros((NO, len(DETS)))
    for m in (2, 1, 0, -1, -2):
        a, b = ORB.index((m, 1)), ORB.index((-m, -1))
        for c, d in enumerate(DETS):
            r = apply_ops([(b, False), (a, False)], d)
            if r: Pm[r[1][0], c] += (-1) ** m * r[0]
    return L2, S2, Pm.T @ Pm, Lz, Sz

def classify(F):
    H = coulomb(F); L2, S2, PP, Lz, Sz = angular()
    # stretched states only (M_L = L, M_S = S) give one representative per term; diagonalize H + small tags
    w, V = np.linalg.eigh(H + 1e-6 * L2 + 1e-7 * S2)
    terms = {}
    for e, v in zip(w, V.T):
        L = (-1 + math.sqrt(1 + 4 * (v @ L2 @ v))) / 2; S = (-1 + math.sqrt(1 + 4 * (v @ S2 @ v))) / 2
        key = (round(2 * S + 1), LET[round(L)], round(float(v @ H @ v), 9))
        if key not in terms: terms[key] = {'count': 0, 'pair': float(v @ PP @ v)}
        terms[key]['count'] += 1
    return H, terms, (L2, S2, PP)

def racah_closed(A, B, C):
    r = math.sqrt(193 * B * B + 8 * B * C + 4 * C * C)
    return {'4F': 3 * A - 15 * B, '4P': 3 * A, '2G': 3 * A - 11 * B + 3 * C, '2P': 3 * A - 6 * B + 3 * C, '2H': 3 * A - 6 * B + 3 * C,
            '2F': 3 * A + 9 * B + 3 * C, '2D-': 3 * A + 5 * B + 5 * C - r, '2D+': 3 * A + 5 * B + 5 * C + r}

def F_from_ABC(A, B, C):
    F4 = 63 * C / 5; F2 = (441 * B + 5 * F4) / 9; F0 = A + F4 / 9
    return {0: F0, 2: F2, 4: F4}

def route2():
    A, B, C = 0.7, 1.0, 4.3              # generic test values (any units)
    H, terms, (L2, S2, PP) = classify(F_from_ABC(A, B, C))
    found = sorted([f'{k[0]}{k[1]}' for k in terms for _ in range(1)])
    counts = {}
    for (mult, L, e), d in terms.items(): counts.setdefault(f'{mult}{L}', []).append((e, d['count'], d['pair']))
    closed = racah_closed(A, B, C)
    res = 0.0; table = []
    for t, lst in counts.items():
        lst.sort()
        for i, (e, n, pair) in enumerate(lst):
            key = t if t != '2D' else ('2D-' if i == 0 else '2D+')
            res = max(res, abs(e - closed[key]))
            table.append({'term': t, 'energy': e, 'closed_form': closed[key], 'states': n, 'pair_PdagP_per_state': pair})
    total = sum(r['states'] for r in table)
    # seniority of the two ²D: P†P = 0 marks seniority 3 (no removable pair), nonzero marks seniority 1
    d2 = sorted([r for r in table if r['term'] == '2D'], key=lambda r: r['energy'])
    sen = {('lower' if i == 0 else 'upper'): r['pair_PdagP_per_state'] for i, r in enumerate(d2)}   # P†P per state; 0 ↔ seniority 3, 4 ↔ seniority 1
    return {'test_parameters': {'A': A, 'B': B, 'C': C}, 'terms': table, 'determinants': len(DETS), 'states_counted': total,
            'closed_form_max_residual': res, 'seniority_2D': sen}, sorted(set(f'{t["term"]}' for t in table))

# ---------------- Route 3: experiment (NIST ASD, V III, 3d³) ----------------
NIST_V_III = {   # term: [(J, level cm⁻¹)], NIST Atomic Spectra Database, V III, retrieved 25 December 2026
    '4F': [(1.5, 0.0), (2.5, 145.5), (3.5, 341.5), (4.5, 583.8)],
    '4P': [(0.5, 11513.8), (1.5, 11591.8), (2.5, 11769.7)],
    '2G': [(3.5, 11966.3), (4.5, 12187.0)],
    '2P': [(1.5, 15550.3), (0.5, 15579.8)],
    '2D(seniority 3)': [(1.5, 16330.5), (2.5, 16374.7)],
    '2H': [(4.5, 16810.9), (5.5, 16977.6)],
    '2F': [(3.5, 27727.8), (2.5, 27846.8)],
    '2D(seniority 1)': [(2.5, 42267.4), (1.5, 42371.2)],
}
LOF = {'S': 0, 'P': 1, 'D': 2, 'F': 3, 'G': 4, 'H': 5, 'I': 6}
def route3():
    centroid = {t: sum((2 * J + 1) * E for J, E in lv) / sum(2 * J + 1 for J, _ in lv) for t, lv in NIST_V_III.items()}
    keymap = {'4F': '4F', '4P': '4P', '2G': '2G', '2P': '2P', '2H': '2H', '2F': '2F', '2D(seniority 3)': '2D-', '2D(seniority 1)': '2D+'}
    obs = np.array([centroid[t] for t in keymap]); Ls = np.array([LOF[k[1]] for k in keymap.values()])
    def fit(trees):
        best = None
        for gamma in np.linspace(2.0, 8.0, 6001):            # gamma = C/B, then linear least squares
            X = np.array([[1.0, racah_closed(0, 1, gamma)[k]] + ([L * (L + 1)] if trees else []) for k, L in zip(keymap.values(), Ls)])
            coef, *_ = np.linalg.lstsq(X, obs, rcond=None); r = obs - X @ coef; rms = math.sqrt(np.mean(r ** 2))
            if best is None or rms < best[0]: best = (rms, gamma, coef, r)
        rms, gamma, coef, r = best
        out = {'B_cm-1': coef[1], 'C_cm-1': gamma * coef[1], 'C_over_B': gamma, 'rms_cm-1': rms, 'residuals_cm-1': dict(zip(keymap, r.tolist())), 'parameters': 3 + trees}
        if trees: out['alpha_cm-1'] = coef[2]
        return out
    plain, trees = fit(False), fit(True)
    # seniority content of the two ²D terms at the plain Racah fit (Coulomb mixes seniorities 1 and 3 in d³)
    B, C = plain['B_cm-1'], plain['C_cm-1']
    H, terms, (L2, S2, PP) = classify(F_from_ABC(0.0, B, C))
    d2 = sorted([(e, d['pair']) for (mult, L, e), d in terms.items() if mult == 2 and L == 'D'])
    # P†P is 0 on seniority 3 and 4 on seniority 1 (per state, d³); the weight of seniority 1 is pair / 4
    sen = [{'energy_above_4F_cm-1': e - racah_closed(0, B, C)['4F'], 'weight_seniority_1': pp / 4, 'weight_seniority_3': 1 - pp / 4} for e, pp in d2]
    return {'source': 'NIST Atomic Spectra Database, V III (Kramida, Ralchenko, Reader and NIST ASD Team, DOI 10.18434/T4W30F), retrieved 25 December 2026',
            'centroids_cm-1': centroid, 'fit_racah': plain, 'fit_racah_trees': trees, 'seniority_of_2D_at_fit': sen,
            'order_observed': sorted(centroid, key=centroid.get)}

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--out', default=None); a = ap.parse_args()
    r1, terms1 = route1(); r2, terms2 = route2(); r3 = route3()
    textbook = sorted(['4F', '4P', '2H', '2G', '2F', '2D', '2D', '2P'])
    checks = {
        'route1_terms_equal_textbook_d3': terms1 == textbook,
        'route2_terms_equal_textbook_d3_distinct': terms2 == sorted(set(textbook)),
        'route2_two_2D_terms': sum(1 for t in r2['terms'] if t['term'] == '2D') == 2,
        'route2_states_120': r2['states_counted'] == 120 == r2['determinants'],
        'route2_closed_forms_reproduced': r2['closed_form_max_residual'] < 1e-5,
        'route2_2D_pair_sum_is_4': abs(sum(r2['seniority_2D'].values()) - 4) < 1e-9,
        'route3_lower_2D_mostly_seniority_3_as_NIST_labels': r3['seniority_of_2D_at_fit'][0]['weight_seniority_3'] > 0.5,
        'route3_observed_order_P_H_neighbours': abs(r3['centroids_cm-1']['2P'] - r3['centroids_cm-1']['2H']) < 2000,
        'route3_8_terms_observed': len(r3['centroids_cm-1']) == 8,
        'E47_D_multiplicity_5': r1['D']['multiplicity'] == 5, 'E47_H_multiplicity_2': r1['H']['multiplicity'] == 2,
        'E47_H_is_one_mixed_copy': r1['H'] == {'multiplicity': 2, 'symmetric': 0, 'mixed': 1, 'antisymmetric': 0},
        'E47_D_is_one_symmetric_two_mixed': r1['D'] == {'multiplicity': 5, 'symmetric': 1, 'mixed': 2, 'antisymmetric': 0},
    }
    checks = {k: bool(v) for k, v in checks.items()}
    out = {'id': 'MC-QCLOCK-ORBITALS-PARITY-20261225-001', 'route1_carrier_S3': r1, 'route1_terms': terms1,
           'route2_fock_d3': r2, 'route3_experiment_V_III': r3, 'checks': checks, 'pass': all(checks.values())}
    print(json.dumps({'checks': checks, 'fit_racah': {k: v for k, v in r3['fit_racah'].items() if k != 'residuals_cm-1'}, 'fit_trees': {k: v for k, v in r3['fit_racah_trees'].items() if k != 'residuals_cm-1'}, 'seniority_2D_fit': r3['seniority_of_2D_at_fit'], 'closed_form_residual': r2['closed_form_max_residual']}, indent=1, default=float))
    if a.out:
        with open(a.out, 'w') as f: json.dump(out, f, indent=1, default=float)
    raise SystemExit(0 if out['pass'] else 1)

if __name__ == '__main__': main()
