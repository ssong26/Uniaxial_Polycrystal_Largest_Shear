"""Floating point, not part of the proofs. Conditions (3.2), (3.3) at random points of the range, and the semidefinite bound around the end of the range."""
from tools import *
r=np.random.default_rng(3);w1=w2=9;W=np.kron(Zt,I5)
for _ in range(3000):
    p=r.uniform(.01,3.75);k=(1+p)**2;dm=min(np.roots([1+2*k,2*p-5*k,p*p]).real);d=dm*r.uniform(.02,.98)
    if 4*p+10*d>15: continue
    A=2*(p+d)**2/(5*d-2*d*d)-2-4*p;C=fam(A,r2*p)
    t=[1/(1-d),1,(5+p-d)/(5+6*p-d-2*d*p),1,(15-10*d-4*p)/(15+11*p-10*d-6*d*p),-(5-2*d)/(2*(5+4*p-3*d-2*d*p))]
    T=sum(a*b for a,b in zip(t,F));S=np.kron(np.linalg.inv(C),I5)
    w1=min(w1,np.linalg.eigvalsh(S-T)[0]);w2=min(w2,np.linalg.eigvalsh(W.T@T@W)[0]);assert abs(gn(C,np.array([0,0,1.]))-(1-d))<1e-9
print('independent float: min eig crystal %.1e modes %.1e'%(w1,w2))
for A in(20,60,200):
    for p in(3,3.4,3.7,4,6):
        if A>2*p*p:
            C=fam(A,r2*p);G=gn(C,np.array([0,0,1.]));print(A,p,'4p+10d=%.2f'%(4*p+10*(1-G)),'g %.6f sdp %.6f'%(G,sdp(C,'max')))
