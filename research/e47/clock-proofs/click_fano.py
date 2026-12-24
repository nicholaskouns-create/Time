"""The click channel of the matched quantum clock is a resonantly driven two-level atom.
Checks the long-time Fano factor F = 1 - 24 c^2 g^2 / (g^2 + 8 c^2)^2 and its minimum 1/4.
Python 3 with numpy and sympy.  Run: python3 click_fano.py"""
import numpy as np, sympy as sp
n = 0
def ok(s, c):
    global n
    assert c, s
    n += 1; print('ok ', s)
def tilted(c, g, s):
    # flag states |0> (in E47), |1> (syndrome); H = c(|0><1| + |1><0|), R = sqrt(g)|0><1|
    H = np.array([[0, c], [c, 0]], complex); R = np.sqrt(g) * np.array([[0, 1], [0, 0]], complex); I = np.eye(2)
    L = lambda A, B: np.kron(A, B.T)          # rho -> A rho B, row-major vectorisation
    RR = R.conj().T @ R
    return -1j*(L(H, I) - L(I, H)) + np.exp(s)*L(R, R.conj().T) - 0.5*(L(RR, I) + L(I, RR))
def cumulants(c, g, h=1e-4):
    lam = lambda s: max(np.linalg.eigvals(tilted(c, g, s)), key=lambda z: z.real).real
    l1, l0, lm = lam(h), lam(0), lam(-h)
    return (l1 - lm)/(2*h), (l1 - 2*l0 + lm)/h**2
F = lambda c, g: 1 - 24*c*c*g*g/(g*g + 8*c*c)**2
worst = 0
for c, g in [(1, 1), (1, 2*np.sqrt(2)), (0.3, 5), (2, 0.7), (1, 10)]:
    J, D = cumulants(c, g)
    worst = max(worst, abs(J - 4*c*c*g/(g*g + 8*c*c)), abs(D/J - F(c, g)))
ok('full counting statistics give J = 4c^2 g/(g^2+8c^2) and the Fano factor formula', worst < 1e-5)
x = sp.symbols('x', positive=True); Fx = 1 - 24*x/(x + 8)**2
ok('minimum at g^2/c^2 = 8, where F = 1/4', sp.solve(sp.diff(Fx, x), x) == [8] and Fx.subs(x, 8) == sp.Rational(1, 4))
ok('F -> 1 for weak and for strong driving', sp.limit(Fx, x, 0) == 1 and sp.limit(Fx, x, sp.oo) == 1)
W, G = sp.symbols('Omega gamma', positive=True)
ok('with Rabi frequency 2c this is Mandel’s resonance-fluorescence result 1 - 6 W^2 G^2/(G^2 + 2W^2)^2',
   sp.simplify((1 - 6*W**2*G**2/(G**2 + 2*W**2)**2).subs(W, 2*sp.Symbol('c', positive=True)) - (1 - 24*sp.Symbol('c', positive=True)**2*G**2/(G**2 + 8*sp.Symbol('c', positive=True)**2)**2)) == 0)
ok('so the clicks alone give at most N = 1/F = 4 ticks of accuracy', 1/Fx.subs(x, 8) == 4)
print(n, 'checks passed')
