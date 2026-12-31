"""Floating-point tools, written independently of the exact programs: tensors on V=Sym(3), laminates, invariant forms, semidefinite bound."""
import numpy as np
r2,r3,r6=2**.5,3**.5,6**.5
B=[np.eye(3)/r3,np.diag([1,-1,0])/r2,np.diag([-1,-1,2])/r6]
for i,j in((1,2),(0,2),(0,1)):
    m=np.zeros((3,3));m[i,j]=m[j,i]=1/r2;B.append(m)
B=np.array(B)
def vec(m):return np.einsum('kij,ij->k',B,m)
def rotV(R):return np.einsum('kij,ia,jb,lab->kl',B,R,R,B)
def Nn(n):return np.array([vec((np.outer(n,u)+np.outer(u,n))/2) for u in np.eye(3)]).T
def uni(c11,c12,c13,c33,c44):
    # from quadratic form
    def ap(e):
        s=np.zeros((3,3));t=c12*(e[0,0]+e[1,1])+c13*e[2,2]
        s[0,0]=(c11-c12)*e[0,0]+t;s[1,1]=(c11-c12)*e[1,1]+t;s[0,1]=s[1,0]=(c11-c12)*e[0,1]
        s[2,2]=c13*(e[0,0]+e[1,1])+c33*e[2,2]
        for i in(0,1):s[i,2]=s[2,i]=2*c44*e[i,2]
        return s
    return np.array([vec(ap(b)) for b in B]).T
def fam(A,U,b=1.):
    C=b*np.eye(6);C[0,0]=A;C[0,2]=C[2,0]=U;return C
def cub(a,x,y): return np.diag([a,x,x,y,y,y]).astype(float)
# T basis
L=[]
for k in range(3):
    W=np.zeros((3,3));i,j=(k+1)%3,(k+2)%3;W[i,j]=-1;W[j,i]=1
    L.append(np.array([vec(W@b-b@W) for b in B]).T)
Ld=[l[1:,1:] for l in L]
I5=np.eye(5)
J=[np.kron(l,I5)+np.kron(I5,l) for l in Ld]
Cas=-sum(j@j for j in J);w,v=np.linalg.eigh(Cas)
F=[]
def emb(X):M=np.zeros((30,30));M[5:,5:]=X;return M
for l in range(5):
    q=v[:,abs(w-l*(l+1))<1e-6];assert q.shape[1]==2*l+1;F.append(emb(q@q.T))
M=np.zeros((30,30));M[:5,:5]=I5;F.append(M)
M=np.zeros((30,30))
for a in range(5):
    for b in range(5):
        s=(B[a+1]@B[b+1]+B[b+1]@B[a+1])/2;M[:5,5+5*a+b]=vec(s)[1:]/r3
F.append(M+M.T)
Zs=np.linalg.qr(Nn(np.array([0,0,1.])))[0]          # strains
Zt=np.linalg.svd(Nn(np.array([0,0,1.])).T)[2][3:].T # stresses with sigma n=0
def sdp(C,side='min',full=False):
    import cvxpy as cp      # only needed here
    X,Z=(C,Zs) if side=='min' else (np.linalg.inv(C),Zt)
    t=cp.Variable(7);T=sum(t[i]*F[i] for i in range(7));W=np.kron(Z,I5);sy=lambda m:(m+m.T)/2
    p=cp.Problem(cp.Maximize(t[0]),[sy(np.kron(X,I5)-T)>>0,sy(W.T@T@W)>>0]);p.solve(solver=cp.CLARABEL)
    g=t.value[0] if side=='min' else 1/t.value[0]
    return (g,t.value,p.status) if full else g
def gn(C,n):
    N=Nn(n);K=np.linalg.inv(N.T@C@N);X=(C@N)[1:];Y=N[1:]
    # tr C_D -5g - tr (X-gY)K(X-gY)^T
    a=-np.trace(Y@K@Y.T);b=-5+2*np.trace(X@K@Y.T);c=np.trace(C[1:,1:])-np.trace(X@K@X.T)
    return (-b-np.sqrt(b*b-4*a*c))/(2*a)
def lam(C1,C2,th,n):
    N=Nn(n);D=C1-C2;K=np.linalg.inv((1-th)*N.T@C1@N+th*N.T@C2@N)
    return th*C1+(1-th)*C2-th*(1-th)*D@N@K@N.T@D
def rot(q):
    q=q/np.linalg.norm(q);a,b,c,d=q
    return np.array([[a*a+b*b-c*c-d*d,2*(b*c-a*d),2*(b*d+a*c)],[2*(b*c+a*d),a*a-b*b+c*c-d*d,2*(c*d-a*b)],[2*(b*d-a*c),2*(c*d+a*b),a*a-b*b-c*c+d*d]])
def voigt(C):return np.trace(C[1:,1:])/5
def reuss(C):return 5/np.trace(np.linalg.inv(C)[1:,1:])
