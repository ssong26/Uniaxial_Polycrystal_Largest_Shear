"""Floating point, not part of the proofs. A=900, B=1, p=20: layers of a laminate M of five rotated crystals beat g.
The parameters of M were found by random search; here they are fixed. Then many explicit lamination steps with the 60 rotations."""
import numpy as np, itertools
from tools import *
X=np.array([0.2243, 2.1509, 5.032, 3.656, 0.5911, 3.0011, 3.3142, 1.5708, 5.9554, 0.7522, 2.9171, 3.0104, 3.9271, 4.6176, 4.1517, 5.9015, 1.01, 4.2125, 4.7123, 2.5807, 0.118, 6.1638, 1.5708, 1.6563, 5.2907])
A,p=900,20; C=fam(A,r2*p); n=np.array([0,0,1.]); g=gn(C,n)
def un(a): return np.array([np.sin(a[0])*np.cos(a[1]),np.sin(a[0])*np.sin(a[1]),np.cos(a[0])])
def rz(t): c,s=np.cos(t),np.sin(t); return np.array([[c,-s,0],[s,c,0],[0,0,1]])
def ry(t): c,s=np.cos(t),np.sin(t); return np.array([[c,0,s],[0,1,0],[-s,0,c]])
def build(x):
    M=None
    for j in range(5):
        y=x[5*j:5*j+5]; Q=rotV(rz(y[1])@ry(y[0])); c=Q@C@Q.T
        M=c if M is None else lam(M,c,np.sin(y[2])**2,un(y[3:]))
    return M
def icosahedral():
    f=(1+5**.5)/2; q=[tuple(s*(i==j) for i in range(4)) for j in range(4) for s in (1,-1)]+[tuple(x/2 for x in s) for s in itertools.product((1,-1),repeat=4)]
    ev=[P for P in itertools.permutations(range(4)) if sum(P[a]>P[b] for a in range(4) for b in range(a+1,4))%2==0]
    for s in itertools.product((1,-1),repeat=3):
        b=(0,s[0]/2,s[1]/(2*f),s[2]*f/2); q+=[tuple(b[P[i]] for i in range(4)) for P in ev]
    out=[]
    for x in q:
        R=rot(np.array(x,float))
        if not any(np.allclose(R,S) for S in out): out.append(R)
    assert len(out)==60; return out
if __name__=='__main__':
    M0=build(X); print('formula g = %.6f, fixed point with layers of the laminate = %.6f'%(g,gn(M0,n))); G=icosahedral()
    rng=np.random.default_rng(0); M=C; RM=[rotV(R) for R in G]; L0=[r@M0@r.T for r in RM]
    for f,T in((.02,60),(.005,20),(.001,10)):
        for it in range(int(T/f)//60):
            for k in rng.permutation(60): M=lam(L0[k],M,f,G[k]@n)
        w=np.linalg.eigvalsh(M[1:,1:]); print('layer fraction',f,'eigenvalues on D between %.6f and %.6f'%(w[0],w[-1]))
