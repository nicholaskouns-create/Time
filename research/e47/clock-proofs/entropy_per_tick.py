"""Entropy per tick of the Quantum Clock's click channel, from first principles.
Python 3 with numpy, scipy and sympy.  Run: python3 entropy_per_tick.py

Model.  The flag has |0> (in E47) and |1> (syndrome). H = c(|0><1| + |1><0|) + D|1><1|.
Recovery |1> -> |0> at rate g is a tick (+1). Make it thermodynamically consistent by allowing
the reverse jump |0> -> |1> at rate g e^(-sigma), which un-ticks (-1).  Local detailed balance
gives each net tick the entropy sigma (in units of k_B):  the entropy production rate is
sigma (J_plus - J_minus) = sigma J, so the entropy per tick is exactly sigma.  The coherent
coupling c is Hamiltonian and costs no entropy.  The clock as first written has no reverse
jump: e^(-sigma) = 0, so its entropy per tick is infinite.
"""
import numpy as np, sympy as sp
from scipy.optimize import minimize_scalar, brentq
n = 0
def ok(s, c, note=''):
    global n
    assert c, s
    n += 1; print('ok ', s, note)
def gen(c, g, d, sig, s):
    H = np.array([[0, c], [c, d]], complex); I = np.eye(2)
    Lp = np.sqrt(g)*np.array([[0, 1], [0, 0]], complex); Lm = np.sqrt(g*np.exp(-sig))*np.array([[0, 0], [1, 0]], complex)
    L = lambda A, B: np.kron(A, B.T)
    def D_(K, ph): KK = K.conj().T @ K; return ph*L(K, K.conj().T) - 0.5*(L(KK, I) + L(I, KK))
    return -1j*(L(H, I) - L(I, H)) + D_(Lp, np.exp(s)) + D_(Lm, np.exp(-s))
def fcs(c, g, d, sig, h=1e-4):
    lam = lambda s: max(np.linalg.eigvals(gen(c, g, d, sig, s)), key=lambda z: z.real).real
    a, b0, m = lam(h), lam(0), lam(-h); J = (a - m)/(2*h); return J, (a - 2*b0 + m)/h**2/J
def steady(c, g, d, sig):
    w, v = np.linalg.eig(gen(c, g, d, sig, 0)); r = v[:, np.argmin(abs(w))].reshape(2, 2); return (r/np.trace(r)).real
# 1. entropy per tick is sigma
worst = 0
for c, g, d, sig in [(1, 1, 0, 2), (.4, 1, .3, 4), (2, 3, 1, .7)]:
    r = steady(c, g, d, sig); Jp, Jm = g*r[1, 1], g*np.exp(-sig)*r[0, 0]; J, _ = fcs(c, g, d, sig)
    worst = max(worst, abs(J - (Jp - Jm)), abs(sig*(Jp - Jm)/J - sig))
ok('net tick rate J = J+ - J-, and entropy production sigma J gives entropy per tick sigma', worst < 1e-6)
# 2. closed form on resonance, e = exp(-sigma), x = 8c^2/g^2
def Fclosed(c, g, sig):
    e = np.exp(-sig); x = 8*c*c/(g*g); A = (1 + e)**2; b = 10*e - 1 - e*e
    return (1 + e)/(1 - e)*(x*x + b*x + A*A)/(A + x)**2
worst = max(abs(fcs(c, g, 0, s)[1] - Fclosed(c, g, s)) for c, g, s in [(1, 1, 1), (.3, 1, 3), (2, 5, .5), (.36, 1, 4), (1, .4, 8)])
ok('F = coth(sigma/2) (x^2 + (10e - 1 - e^2) x + (1+e)^4)/((1+e)^2 + x)^2 matches full counting statistics', worst < 1e-5)
ok('with no reverse jumps it is the earlier F = 1 - 24 c^2 g^2/(g^2 + 8 c^2)^2', abs(Fclosed(.7, 1.3, 60) - (1 - 24*.49*1.69/(1.69 + 8*.49)**2)) < 1e-12)
# 3. the best coupling and the least F for each sigma
Fmin = lambda s: (1 + np.exp(-s))/(1 - np.exp(-s))*(1 + 14*np.exp(-s) + np.exp(-2*s))/(4*(1 + np.exp(-s))**2)
worst = 0
for s in (.5, 1, 2, 3.6, 6, 12):
    r = minimize_scalar(lambda lc: fcs(np.exp(lc), 1, 0, s)[1], bounds=(-4, 3), method='bounded')
    worst = max(worst, abs(r.fun - Fmin(s)), 1e-3*abs(np.exp(r.x) - (1 + np.exp(-s))/(2*np.sqrt(2))))
    worst = max(worst, abs(fcs((1 + np.exp(-s))/(2*np.sqrt(2)), 1, 0, s)[1] - Fmin(s)))
ok('a numerical search finds the best coupling at c = g(1 + e)/(2 sqrt 2), where F = coth(sigma/2)(1 + 14e + e^2)/(4(1+e)^2)', worst < 1e-4)
gr = min(fcs(np.exp(lc), 1, dd, 3.6)[1] for lc in np.linspace(-3, 2, 26) for dd in (.1, .3, .6, 1, 2))
ok('detuning never does better than resonance (scan at sigma = 3.6)', gr >= Fmin(3.6) - 1e-9)
# 4. against the classical thermodynamic uncertainty relation, Q = sigma F >= 2
Q = lambda s: s*Fmin(s)
r = minimize_scalar(Q, bounds=(.01, 20), method='bounded'); s_star = brentq(lambda s: Q(s) - 2, 1, 20)
ok('Q -> 2 as sigma -> 0', abs(Q(1e-4) - 2) < 1e-6)
ok('the clicks beat the classical bound for every sigma below 7.961', abs(s_star - 7.9611) < 1e-3 and all(Q(s) < 2 for s in np.linspace(.05, 7.9, 200)), f'sigma* = {s_star:.4f}')
ok('the best is Q = 1.2459 at sigma = 3.611, 38% below the classical limit', abs(r.fun - 1.2459) < 1e-4 and abs(r.x - 3.6105) < 1e-3, f'F = {Fmin(r.x):.4f}, N = 1/F = {1/Fmin(r.x):.3f} against the classical {r.x/2:.3f}')
ok('above sigma = 7.961 the classical bound is the stronger one; as sigma grows F -> 1/4', Q(10) > 2 and abs(Fmin(60) - .25) < 1e-12)
# 5. the algebra the provers check
e, x = sp.symbols('e x'); A = (1 + e)**2; b = 10*e - 1 - e**2
ok('optimum certificate: 4A(x^2 + b x + A^2) - (2A + b)(A + x)^2 = 3(1 - e)^2 (x - A)^2',
   sp.expand(4*A*(x**2 + b*x + A**2) - (2*A + b)*(A + x)**2 - 3*(1 - e)**2*(x - A)**2) == 0)
print(n, 'checks passed')
