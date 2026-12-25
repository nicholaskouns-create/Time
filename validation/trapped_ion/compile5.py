import numpy as np, math, json
from scipy.linalg import expm, eigh
from scipy.optimize import minimize
import os
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, '..', '..', 'data', 'ion-protocol.json')
src=open(os.path.join(HERE, 'ion_protocol.py')).read(); exec(src[:src.index('# ---------------- formalism checks')])
def rot(n, th): return expm(-1j * th * (n[0] * Jx + n[1] * Jy + n[2] * Jz))
def fid_logical(J, psi, v): r = logical_rho(J, v); return float(np.real(np.vdot(psi, r @ psi)))
X12, X23 = dot(0,1).real, dot(1,2).real
def lb(O,J): cols=S[J]; return np.array([[cols[a][:,0]@O@cols[b][:,0] for b in range(len(cols))] for a in range(len(cols))])
Hs=[lb(X12,2), lb(X23,2)]
eig=[eigh(H) for H in Hs]
def U_of(H_i,t): w,V=eig[H_i]; return (V*np.exp(-1j*t*w))@V.conj().T
def f_and_grad(ts,T):
    L=len(ts); Us=[U_of(k%2,t) for k,t in enumerate(ts)]
    # forward products
    fwd=[np.eye(5,dtype=complex)]
    for U in Us: fwd.append(U@fwd[-1])
    W=fwd[-1]; tr=np.trace(T.conj().T@W); f=1-abs(tr)**2/25
    bwd=np.eye(5,dtype=complex); g=np.zeros(L)
    for k in range(L-1,-1,-1):
        # d/dt_k of W = bwd @ (-i H_k U_k) @ fwd[k]
        dW=bwd@(-1j*Hs[k%2]@Us[k])@fwd[k]
        g[k]=-2*np.real(np.conj(tr)*np.trace(T.conj().T@dW))/25
        bwd=bwd@Us[k]
    return f,g
w5=np.exp(2j*math.pi/5); F5=np.array([[w5**(j*k) for k in range(5)] for j in range(5)])/math.sqrt(5); X5=np.roll(np.eye(5),1,axis=0)
res={}
for name,T in (('F5',F5),('X5',X5)):
    best=None
    for L in (16,20,24,30,40):
        for _ in range(40):
            r=minimize(f_and_grad,rng.uniform(0,2*math.pi,L),args=(T,),jac=True,method='L-BFGS-B',options={'maxiter':5000,'ftol':1e-16,'gtol':1e-12})
            if best is None or r.fun<best[0]: best=(r.fun,L,r.x)
            if best[0]<1e-12: break
        if best[0]<1e-12: break
    f,L,ts=best
    Uphys=np.eye(125,dtype=complex)
    for k,tk in enumerate(ts): Uphys=expm(-1j*tk*(X12 if k%2==0 else X23))@Uphys
    fs=[fid_logical(2,T@psi,Uphys@encode(2,psi,haar(5))) for psi in (haar(5) for _ in range(60))]
    nvec=rng.normal(size=3); nvec/=np.linalg.norm(nvec); R=np.kron(np.kron(rot(nvec,1.1),rot(nvec,1.1)),rot(nvec,1.1))
    res[name]={'pulses':L,'logical_infidelity':float(f),'encoded_state_fidelity_on_125_dim_register':float(np.mean(fs)),'min_encoded_fidelity':float(np.min(fs)),
               'commutator_with_collective_rotation':float(np.linalg.norm(Uphys@R-R@Uphys,2)),'total_pulse_area':float(np.sum(ts)),'pulse_times':[float(x) for x in ts]}
    print(name,L,f,np.mean(fs),res[name]['commutator_with_collective_rotation'])
d=json.load(open(OUT)); d['step3']['compiled_logical_gates']=res; json.dump(d,open(OUT,'w'),indent=1)
