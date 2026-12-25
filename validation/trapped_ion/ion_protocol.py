#!/usr/bin/env python3
"""Three trapped ions, five levels each: the E47 protocol, simulated.

Register: V2⊗V2⊗V2 (125 states). Everything is built from the formalism itself:
  C = total Casimir, K = (C − 6I)(C − 30I), P47 = C(C−2I)(C−12I)(C−20I)(C−31I)(C−42I)/1814400,
  Ω_c = Tr P47 / 125 = 47/125, Γ = I − K²/99144.
Step 1  measure {P47, I − P47}: Haar-random states, the fully mixed state, shot noise, readout and gate noise.
Step 2  store a ququint in M2 (and the clock pair C = 6 | 30) under
        (a) engineered collective SU(2) rotations, (b) collective dephasing with a field gradient
        (the D5/2 five-sublevel encoding of 40Ca+), (c) full collective SU(2) field noise with a quadratic
        shift (the F = 2 encoding of 137Ba+); against one unencoded ququint under the same noise.
Step 3  exchange from native two-ion primitives exp(−iθ Jα⊗Jα) (Trotter), and logical gates compiled from
        exchange pulses (qudit Fourier F5 and shift X5 on the protected ququint).
Noise strengths are dimensionless phases per storage window; no device numbers are assumed.
"""
import json, math, sys
import os
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, '..', '..', 'data', 'ion-protocol.json')
import numpy as np
from scipy.linalg import expm, null_space
from scipy.optimize import minimize

rng = np.random.default_rng(47125)
m = np.arange(2, -3, -1); Jp = np.zeros((5, 5))
for k in range(1, 5): Jp[k - 1, k] = math.sqrt(6 - m[k] * (m[k] + 1))
Jx = (Jp + Jp.T) / 2; Jy = (Jp - Jp.T) / 2j; Jz = np.diag(m).astype(float); I5 = np.eye(5); E = np.eye(125)
def site(A, i): ops = [I5, I5, I5]; ops[i] = A; return np.kron(np.kron(ops[0], ops[1]), ops[2])
X, Y, Z = [sum(site(A, i) for i in range(3)) for A in (Jx, Jy, Jz)]
C = (X @ X + Y @ Y + Z @ Z).real
K = (C - 6 * E) @ (C - 30 * E)
P = C @ (C - 2 * E) @ (C - 12 * E) @ (C - 20 * E) @ (C - 31 * E) @ (C - 42 * E) / 1814400
Q = E - P
Gam = E - K @ K / 99144
Jplus = sum(site(Jp, i) for i in range(3))
def dot(a, b): return sum(site(A, a) @ site(A, b) for A in (Jx, Jy, Jz))

# sector bases |α, M⟩ (real), J = 2 and J = 5, and the clock pair from the Quantum Clock (M = 0 states)
def sector(J):
    hw = null_space(np.vstack([Z.real - J * E, Jplus.real, C - J * (J + 1) * E])); hw, _ = np.linalg.qr(hw)
    Jm = Jplus.T.real; cols = []
    for a in range(hw.shape[1]):
        v = hw[:, a]; vs = [v]
        for _ in range(2 * J): v = Jm @ v; v = v / np.linalg.norm(v); vs.append(v)
        cols.append(np.array(vs).T)
    return cols
S = {J: sector(J) for J in (2, 5)}
def encode(J, psi, tau):
    v = np.zeros(125, complex)
    for a, col in enumerate(S[J]): v += psi[a] * (col @ tau)
    return v
def logical_rho(J, v):
    c = np.array([col.T @ v for col in S[J]]); return c @ c.conj().T     # trace over the gauge factor
def haar(d): z = rng.normal(size=d) + 1j * rng.normal(size=d); return z / np.linalg.norm(z)
a_clock = S[2][0][:, 2]; b_clock = S[5][0][:, 5]                       # one C = 6 and one C = 30 state, both M = 0
out = {'formalism': {}}

# ---------------- formalism checks ----------------
ev = np.linalg.eigvalsh(P); out['formalism'] = {
    'rank_P47': int(round(np.trace(P))), 'idempotence_residual': float(np.abs(P @ P - P).max()), 'KP47_residual': float(np.abs(K @ P).max()),
    'Omega_c': float(np.trace(P) / 125), 'Gamma_rate_check': float(np.linalg.norm(Gam - P, 2)), 'Gamma_rate_target': 15 / 17}

# ---------------- STEP 1 ----------------
shots, nstates = 400, 1000
p_true = np.array([np.real(np.vdot(v, P @ v)) for v in (haar(125) for _ in range(nstates))])
counts = rng.binomial(shots, p_true)
est = counts / shots
mixed_counts = rng.binomial(200000, 47 / 125)
beta_sd = math.sqrt(47 * 78 / (125 ** 2 * 126))
# readout: measure in the Casimir eigenbasis (E47 labels = 47 indices), per-ion symmetric confusion e among 5 levels
w, V = np.linalg.eigh(C); order = np.argsort(np.abs(w - 6) * np.abs(w - 30)); V = V[:, order]   # first 47 columns span E47
in47 = np.zeros(125, bool); in47[:47] = True
assert np.allclose(V[:, :47] @ V[:, :47].T, P, atol=1e-9)
def confusion(e):
    M1 = (1 - e) * I5 + e / 4 * (np.ones((5, 5)) - I5)
    return np.kron(np.kron(M1, M1), M1)
def measured_p(rho, e=0.0, depol=0.0):
    rho = (1 - depol) * rho + depol * E / 125
    probs_label = np.real(np.diag(V.T @ rho @ V))                     # basis change, then computational readout
    # readout acts on the computational register after the basis change; labels are a fixed relabelling of indices
    probs_read = confusion(e) @ probs_label
    return float(probs_read[in47].sum())
rows1 = []
for e in (0.0, 0.005, 0.01, 0.02):
    for d in (0.0, 0.05, 0.2):
        rows1.append({'readout_error': e, 'depolarizing': d,
                      'mixed_state': measured_p(E / 125, e, d),
                      'state_in_E47': measured_p(np.outer(V[:, 0], V[:, 0]), e, d),
                      'state_in_complement': measured_p(np.outer(V[:, 60], V[:, 60]), e, d)})
# relaxation toward Ω_c: local depolarizing on each ion, repeated
def local_depol(rho, p):
    for k in range(3):
        r = rho.reshape([5] * 6)
        tr = np.trace(r, axis1=k, axis2=k + 3)                          # partial trace over ion k
        repl = np.einsum('...,ij->...ij', tr, I5 / 5)                   # put I/5 back on ion k
        repl = np.moveaxis(repl, [-2, -1], [k, k + 3]).reshape(125, 125)
        rho = (1 - p) * rho + p * repl
    return rho
traj = {}
for name, v in (('start_in_E47', V[:, 0]), ('start_in_complement', V[:, 60])):
    rho = np.outer(v, v).astype(complex); t = []
    for n in range(41): t.append(float(np.real(np.trace(P @ rho)))); rho = local_depol(rho, 0.05)
    traj[name] = t
out['step1'] = {'haar_states': nstates, 'shots_per_state': shots, 'mean_estimate': float(est.mean()),
                'standard_error': float(est.std(ddof=1) / math.sqrt(nstates)), 'target': 47 / 125,
                'spread_of_true_p_over_states': float(p_true.std(ddof=1)), 'beta_47_78_sd': beta_sd,
                'mixed_state_estimate': float(mixed_counts / 200000), 'mixed_state_shots': 200000,
                'noise_table': rows1, 'relaxation_under_local_depolarizing_p0.05': traj,
                '_hist': np.histogram(p_true, bins=30, range=(0.2, 0.55))[0].tolist()}

# ---------------- STEP 2 ----------------
def rot(n, th):
    g = n[0] * Jx + n[1] * Jy + n[2] * Jz; return expm(-1j * th * g)
def apply3(us, v):
    return np.kron(np.kron(us[0], us[1]), us[2]) @ v
def fid_logical(J, psi, v): r = logical_rho(J, v); return float(np.real(np.vdot(psi, r @ psi)))
def clock_coh(v): return np.vdot(b_clock, v) * np.conj(np.vdot(a_clock, v))   # Tr(|a⟩⟨b| ρ)
def storage(model, sigma, grad=0.0, quad=0.0, trials=400):
    fq, fq1, kap = [], [], []
    psi = haar(5); tau = haar(5); v0 = encode(2, psi, tau); vc = (a_clock + b_clock) / math.sqrt(2)
    for _ in range(trials):
        if model == 'su2':                                              # full collective rotation, angle ~ N(0, σ)
            n = rng.normal(size=3); n /= np.linalg.norm(n); th = rng.normal() * sigma
            us = [rot(n, th * (1 + grad * x)) for x in (-1, 0, 1)]
            us = [u @ expm(-1j * quad * th ** 2 * Jz @ Jz) for u in us]
        else:                                                           # collective dephasing about the field axis
            th = rng.normal() * sigma
            us = [expm(-1j * th * (1 + grad * x) * Jz) @ expm(-1j * quad * th ** 2 * Jz @ Jz) for x in (-1, 0, 1)]
        fq.append(fid_logical(2, psi, apply3(us, v0)))
        fq1.append(abs(np.vdot(psi, us[1] @ psi)) ** 2)                  # one unencoded ququint, same noise
        kap.append(clock_coh(apply3(us, vc)))
    return float(np.mean(fq)), float(np.mean(fq1)), float(abs(np.mean(kap)) / 0.5)
rows2 = []
for model in ('su2', 'z'):
    for sigma in (0.1, 0.5, 2.0):
        for grad in (0.0, 0.01, 0.1):
            for quad in (0.0, 0.01):
                fq, f1, kc = storage(model, sigma, grad, quad)
                rows2.append({'noise': 'collective SU(2) (137Ba+ F=2)' if model == 'su2' else 'collective dephasing (40Ca+ D5/2, 5 sublevels)',
                              'sigma': sigma, 'gradient': grad, 'quadratic': quad, 'ququint_M2_fidelity': fq,
                              'unencoded_ququint_fidelity': f1, 'clock_coherence_kept': kc})
out['step2'] = rows2

# ---------------- STEP 3 ----------------
X12, X23 = dot(0, 1).real, dot(1, 2).real
def logical_block(O, J):
    cols = S[J]; return np.array([[cols[a][:, 0] @ O @ cols[b][:, 0] for b in range(len(cols))] for a in range(len(cols))])
L12, L23 = logical_block(X12, 2), logical_block(X23, 2)
# (a) exchange from native primitives exp(−iθ Jα⊗Jα): Trotter error and protection
def prim(a, b, A, th): return expm(-1j * th * (site(A, a) @ site(A, b)))
t = 0.8; Uex = expm(-1j * t * X12)
trot = []
for n in (1, 2, 4, 8, 16):
    step1 = prim(0, 1, Jx, t / n) @ prim(0, 1, Jy, t / n) @ prim(0, 1, Jz, t / n)
    half = prim(0, 1, Jx, t / (2 * n)) @ prim(0, 1, Jy, t / (2 * n)); step2 = half @ prim(0, 1, Jz, t / n) @ half.conj().T.conj().T
    step2 = prim(0, 1, Jx, t / (2 * n)) @ prim(0, 1, Jy, t / (2 * n)) @ prim(0, 1, Jz, t / n) @ prim(0, 1, Jy, t / (2 * n)) @ prim(0, 1, Jx, t / (2 * n))
    U1 = np.linalg.matrix_power(step1, n); U2 = np.linalg.matrix_power(step2, n)
    # logical action on encoded ququints and leakage of protection: commutator with a random collective rotation
    nvec = rng.normal(size=3); nvec /= np.linalg.norm(nvec); R = np.kron(np.kron(rot(nvec, 1.1), rot(nvec, 1.1)), rot(nvec, 1.1))
    def logical_err(U):
        fs = []
        for _ in range(60):
            psi = haar(5); v = encode(2, psi, haar(5)); target = expm(-1j * t * L12) @ psi
            fs.append(1 - fid_logical(2, target, U @ v))
        return float(np.mean(fs))
    trot.append({'steps': n, 'first_order_logical_infidelity': logical_err(U1), 'second_order_logical_infidelity': logical_err(U2),
                 'first_order_commutator_with_collective_rotation': float(np.linalg.norm(U1 @ R - R @ U1, 2)),
                 'second_order_commutator_with_collective_rotation': float(np.linalg.norm(U2 @ R - R @ U2, 2)),
                 'exact_exchange_commutator': float(np.linalg.norm(Uex @ R - R @ Uex, 2))})
# (b) compile logical gates on M2 from exchange pulses only
w5 = np.exp(2j * math.pi / 5)
F5 = np.array([[w5 ** (j * k) for k in range(5)] for j in range(5)]) / math.sqrt(5)
X5 = np.roll(np.eye(5), 1, axis=0)
# the logical blocks are written in the highest-weight basis; the target is defined in that basis
def seq(ts):
    U = np.eye(5, dtype=complex)
    for k, tk in enumerate(ts): U = expm(-1j * tk * (L12 if k % 2 == 0 else L23)) @ U
    return U
def infid(ts, T): return 1 - abs(np.trace(T.conj().T @ seq(ts))) ** 2 / 25
compiled = {}
for name, T in (('F5', F5), ('X5', X5)):
    best = None
    for L in (8, 10, 12, 14):
        for _ in range(30):
            r = minimize(infid, rng.uniform(0, 2 * math.pi, L), args=(T,), method='BFGS', options={'maxiter': 2000, 'gtol': 1e-12})
            if best is None or r.fun < best[0]: best = (r.fun, L, r.x)
        if best[0] < 1e-12: break
    f, L, ts = best
    # run the compiled pulses on the full 125-dim register: physical exchange on encoded states
    Uphys = np.eye(125, dtype=complex)
    for k, tk in enumerate(ts): Uphys = expm(-1j * tk * (X12 if k % 2 == 0 else X23)) @ Uphys
    Ulog = seq(ts); ph = np.trace(T.conj().T @ Ulog); ph /= abs(ph)
    fs = []
    for _ in range(60):
        psi = haar(5); v = encode(2, psi, haar(5)); fs.append(fid_logical(2, T @ psi, Uphys @ v))
    compiled[name] = {'pulses': L, 'logical_infidelity': float(f), 'pulse_times': [float(x) for x in ts],
                      'encoded_state_fidelity_on_125_dim_register': float(np.mean(fs)), 'total_pulse_area': float(np.sum(np.abs(ts)))}
out['step3'] = {'trotter_exchange_t0.8': trot, 'compiled_logical_gates': compiled,
                'note': 'primitive: exp(−iθ Jα⊗Jα) between two ions (a spin-j Mølmer–Sørensen-type gate), α = x, y, z'}

json.dump(out, open(OUT, 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != 'step2'}, indent=1, default=float)[:6000])
for r in rows2: print(r)
