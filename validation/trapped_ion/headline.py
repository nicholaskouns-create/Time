import numpy as np, math, json
H = {}
import os
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, '..', '..', 'data', 'ion-protocol.json')
src=open(os.path.join(HERE, 'ion_protocol.py')).read(); exec(src[:src.index('# ---------------- formalism checks')])
spec=np.unique(np.rint(np.linalg.eigvalsh(C)).astype(int)); print('spectrum',spec,'mod 24',spec%24)
W=expm(-1j*math.pi*C/12); LCU=sum(np.linalg.matrix_power(1j*W,k) for k in range(12))/12
H['lcu_residual'] = float(np.abs(LCU-P).max()); H['C_mod_24'] = {int(c): int(c % 24) for c in spec}
print('P47 = (1/12) Σ (iW)^k residual:', np.abs(LCU-P).max())
# W from exchange: C = 18 + 2(J1·J2 + J2·J3 + J1·J3)
Sx=dot(0,1)+dot(1,2)+dot(0,2); H['casimir_from_exchange_residual'] = float(np.abs(C-(18*E+2*Sx)).max())
print('C − (18 + 2Σ) residual:', np.abs(C-(18*E+2*Sx)).max())
# reference states
mvals=[2,1,0,-1,-2]
def basis(i,j,k): v=np.zeros(125); v[i*25+j*5+k]=1; return v
B=basis(0,0,0)                       # |2,2,2⟩
sing=np.zeros(25)
for a,ma in enumerate(mvals):
    b=mvals.index(-ma); sing[a*5+b]=(-1)**(2-ma)/math.sqrt(5)
A=np.kron(sing,np.eye(5)[2])         # singlet(1,2) ⊗ |m=0⟩
H['p_A_singlet_x_m0'] = float(A@P@A); H['p_B_222'] = float(B@P@B); H['p_C_product_basis_average'] = float(np.trace(P)/125); H['ratio_global'] = []; H['ratio_local'] = []; H['montecarlo'] = []
print('p(A)=',A@P@A,' p(B)=',B@P@B,' mean over 125 product basis states =',np.trace(P)/125)
# self-calibrated ratio under noise
def pmeas(rho,d,eps): p=np.real(np.trace(P@((1-d)*rho+d*E/125))); return eps+(1-2*eps)*p
rA,rB=np.outer(A,A),np.outer(B,B); rC=E/125
for d,eps in ((0,0),(0.1,0),(0,0.03),(0.2,0.05)):
    a,b,c=pmeas(rA,d,eps),pmeas(rB,d,eps),pmeas(rC,d,eps); H['ratio_global'].append({'depolarizing': d, 'flip': eps, 'pA': a, 'pB': b, 'pC': c, 'ratio': (c-b)/(a-b)}); print(f'd={d} eps={eps}: pA={a:.4f} pB={b:.4f} pC={c:.4f} contrast={a-b:.4f} ratio={(c-b)/(a-b):.12f}')
# local (per-ion) depolarizing: not of the form αP+βI
def local_depol(rho,p):
    for k in range(3):
        r=rho.reshape([5]*6); tr=np.trace(r,axis1=k,axis2=k+3); repl=np.einsum('...,ij->...ij',tr,I5/5)
        repl=np.moveaxis(repl,[-2,-1],[k,k+3]).reshape(125,125); rho=(1-p)*rho+p*repl
    return rho
for p in (0.01,0.05,0.1):
    a,b,c=[np.real(np.trace(P@local_depol(r.astype(complex),p))) for r in (rA,rB,rC)]
    H['ratio_local'].append({'per_ion_depolarizing': p, 'pA': float(a), 'pB': float(b), 'pC': float(c), 'ratio': float((c-b)/(a-b))})
    print(f'local depol {p}: pA={a:.4f} pB={b:.4f} pC={c:.4f} ratio={(c-b)/(a-b):.5f}')
# Monte Carlo: N shots per reference, ratio estimate spread
rng2=np.random.default_rng(1)
for N in (1000,10000,100000):
    a,b,c=pmeas(rA,0.05,0.01),pmeas(rB,0.05,0.01),pmeas(rC,0.05,0.01)
    est=[]
    for _ in range(2000):
        A_,B_,C_=rng2.binomial(N,a)/N,rng2.binomial(N,b)/N,rng2.binomial(N,c)/N; est.append((C_-B_)/(A_-B_))
    sa=np.sqrt(a*(1-a)/N); sb=np.sqrt(b*(1-b)/N); sc=np.sqrt(c*(1-c)/N); den=a-b
    pred=np.sqrt((sc/den)**2+((c-a)/den**2*sb)**2+((c-b)/den**2*sa)**2)
    H['montecarlo'].append({'shots_per_reference': N, 'depolarizing': 0.05, 'flip': 0.01, 'mean': float(np.mean(est)), 'sd': float(np.std(est)), 'delta_method_sd': float(pred)})
    print(f'N={N}: mean {np.mean(est):.5f} sd {np.std(est):.5f} delta-method {pred:.5f}')

d = json.load(open(OUT)); d['headline'] = H; json.dump(d, open(OUT, 'w'), indent=1, default=float)
