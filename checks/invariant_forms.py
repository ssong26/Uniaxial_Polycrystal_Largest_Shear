"""Module used by max_family.py and general_max.py: the SO(3)-invariant quadratic forms on V x D (V=Sym(3), D trace-free matrices),
in an orthogonal basis with rational entries, the layer strains for the normal e3, and the matrix of a uniaxial crystal.
On import it checks exactly that the forms are invariant."""
import sympy as sp
R=sp.Rational; M3=lambda *r: sp.Matrix(3,3,r)
E=[sp.eye(3),sp.diag(1,-1,0),sp.diag(-1,-1,2),M3(0,0,0,0,0,1,0,1,0),M3(0,0,1,0,0,0,1,0,0),M3(0,1,0,1,0,0,0,0,0)]
ip=lambda A,B: sum(A[i]*B[i] for i in range(9)); n2=[ip(e,e) for e in E]; co=lambda A:[ip(A,E[k])/R(n2[k]) for k in range(6)]
gen=[M3(0,0,0,0,0,-1,0,1,0),M3(0,0,1,0,0,0,-1,0,0),M3(0,-1,0,1,0,0,0,0,0)]
ad=[sp.Matrix([co(W*e-e*W) for e in E]).T for W in gen]                       # 6x6 rational
K=sp.kronecker_product
I5=sp.eye(5); Gram=sp.diag(*[n2[a]*n2[i] for a in range(6) for i in range(1,6)])
L=[K(A,I5)+K(sp.eye(6),A[1:,1:]) for A in ad]; Q=-sum((l*l for l in L),sp.zeros(30)); H=K(sp.diag(1,0,0,0,0,0),I5); Dv=sp.eye(30)-H
P=[]
for l in range(5):
    X=Dv
    for j in range(5):
        if j!=l: X=X*(Q-j*(j+1)*sp.eye(30))/R(l*(l+1)-j*(j+1))
    P.append(Gram*X)
Phi=sp.zeros(5,30)
for a in range(1,6):
    for i in range(1,6):
        Phi[:,5*a+i-1]=sp.Matrix(co((E[a]*E[i]+E[i]*E[a])/2)[1:])
cpl=sp.zeros(30); 
for i in range(5): cpl[i,:]+=n2[i+1]*Phi[i,:]
cpl=cpl+cpl.T; forms=P+[Gram*H,cpl]
assert all((l.T*F+F*l)==sp.zeros(30) for l in L for F in forms), 'invariance'
v=sp.Matrix([R(1,n2[i]) if a==i else 0 for a in range(6) for i in range(1,6)])
z=sp.Matrix([0,0,1]); Nz=sp.Matrix([co((z*sp.eye(3)[k,:]+(z*sp.eye(3)[k,:]).T)/2) for k in range(3)]).T   # 6x3
W=K(Nz,I5)
def crystal(c11,c12,c13,c33,c44):
    def ap(e):
        xx,yy,zz=e[0,0],e[1,1],e[2,2]; s=sp.diag(c11*xx+c12*yy+c13*zz,c12*xx+c11*yy+c13*zz,c13*(xx+yy)+c33*zz)
        s[1,2]=s[2,1]=2*c44*e[1,2]; s[0,2]=s[2,0]=2*c44*e[0,2]; s[0,1]=s[1,0]=(c11-c12)*e[0,1]; return s
    return sp.Matrix(6,6,lambda a,b: ip(E[a],ap(E[b])))
