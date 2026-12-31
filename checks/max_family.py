"""Exact proof steps: largest shear modulus for C = A h.h + U(h.d+d.h) + Id_D, U = sqrt2 p > 0, A > U^2 (units B=1).
d := delta in (0,1), root of 5d-2d^2 = 2(p+d)^2/(A+2+4p).  Claim: 2 mu_max = 1-d if 4p+10d <= 15 (in particular if p<=3).
Stress translation T = sum t_L P_L + t5 |tau|^2 with t1=t3=1.  Run: python max_family.py."""
import sympy as sp, invariant_forms as X
R=sp.Rational; p,d=sp.symbols('p d',positive=True); F=lambda e:sp.factor(sp.cancel(sp.together(e))); Z0=lambda e:sp.cancel(sp.together(e))==0
A=2*(p+d)**2/(5*d-2*d*d)-2-4*p; D=A-2*p*p; g=1-d
a1=5+6*p-d-2*d*p; a2=5+4*p-3*d-2*d*p; a3=15+11*p-10*d-6*d*p
t=[1/g,sp.Integer(1),(5+p-d)/a1,sp.Integer(1),(15-10*d-4*p)/a3,-(5-2*d)/(2*a2)]
assert Z0(1-t[2]-p*(5-2*d)/a1) and Z0(1-t[4]-3*p*(5-2*d)/a3)
# 1. root of the quadratic of Theorem 1.1
c33=(A+2+4*p)/3; c13=c33-1-p; s=(3*A-4*c13-c33)/2; c11=(s+1)/2; c12=(s-1)/2; c44=R(1,2)
assert Z0((3*c33+2*c44)*g**2+c44*(4*c13-c33)*g-c44*((7*c11-5*c12)*c33-2*c13**2)); print('1 ok: g=1-d is the construction')
# 2. crystal: C^-1 = Id_D + (h-Ud)(h-Ud)^T/D ; table |P_L(d x tau)|^2 ; degenerate only for M=0
dd=[0,0,R(1,1),0,0,0]  # coordinate of d along E_2=diag(-1,-1,2) (unnormalised)
tab={}
for m,k in((0,2),(1,3),(2,1)):
    x=sp.zeros(30,1); x[5*2+k-1]=1          # E_2 x E_k
    nn=X.n2[2]*X.n2[k]; tab[m]=[R((x.T*X.forms[L]*x)[0],nn) for L in range(5)]
print('2 table',tab); kap=2*p*p*(-t[5])/(1-t[5]*D)
assert Z0(1+kap*(tab[0][0]/(1-t[0])+tab[0][2]/(1-t[2])+tab[0][4]/(1-t[4]))) and tab[0][1]==tab[0][3]==0 and tab[1][0]==tab[2][0]==0
C=X.crystal(c11,c12,c13,c33,c44); N2=sp.diag(*X.n2); Si=N2*C.inv()*N2; w=sp.Matrix([3/sp.sqrt(3),0,-sp.sqrt(2)*p*6/sp.sqrt(6),0,0,0])
assert (Si-sp.diag(0,*X.n2[1:])-w*w.T/D).applyfunc(lambda e:sp.simplify(e))==sp.zeros(6); print('2 ok: inverse, zero of the M=0 block')
# 3. compatible stresses sigma e3 = 0
Z=sp.Matrix([X.co(m) for m in(sp.diag(1,1,0),sp.diag(1,-1,0),X.E[5])]).T; W=X.K(Z,X.I5)
assert all((sum((X.E[a]*Z[a,j] for a in range(6)),sp.zeros(3))[:,2])==sp.zeros(3,1) for j in range(3))
M=(W.T*sum((a*f for a,f in zip(t,X.forms)),sp.zeros(30))*W).applyfunc(F)
blk=[[0,6],[1,5,14],[2,7,13],[3,8,12],[4,11],[9,10]]
assert sorted(sum(blk,[]))==list(range(15)) and all(M[i,j]==0 for b in blk for i in b for j in range(15) if j not in b)
fac=set(); 
for b in blk:
    B=M.extract(b,b); ms=[F(B[:k,:k].det()) for k in range(1,len(b)+1)]
    if b==[1,5,14]: assert ms.pop()==0
    for m in ms:
        num,de=sp.fraction(m); sg=1
        for q in(num,de):
            c,fs=sp.factor_list(q); sg*=sp.sign(c)
            for f,k in fs:
                v=f.subs({p:1,d:R(1,20)}); sg*=sp.sign(v)**k; fac.add(sp.expand(f*sp.sign(v)))
        assert sg>0
print('3 ok: signs at one point;',len(fac),'factors')
# 4. each factor > 0 for 0<p<=15/4, 0<d<=p/10 (the factor 15-10d-4p by assumption); powers of p removed; Bernstein
u,r=sp.symbols('u r')
def bern(e):
    e=sp.expand(e.subs(d,p*r/10))
    while e.subs(p,0)==0: e=sp.expand(e/p)
    q=sp.Poly(e.subs(p,R(15,4)*u),u,r); m,k=q.degree(u),q.degree(r); c=dict(q.terms())
    return min(sum(c.get((i,j),0)*R(sp.binomial(a,i),sp.binomial(m,i))*R(sp.binomial(l,j),sp.binomial(k,j)) for i in range(a+1) for j in range(l+1)) for a in range(m+1) for l in range(k+1))
for f in sorted(fac|{sp.expand(x) for x in (a1,a2,a3)},key=str):
    if sp.expand(f-(15-10*d-4*p))==0: print('  assumption factor',f); continue
    b=bern(f); assert b>0
    print('  >0:',f,' min coefficient',b)
# 5. A>2p^2 forces d<p/10: f(x)=5x-2x^2-(p+x)^2/(1+p)^2 is concave, f(1)=2, f(p/10)>0, f(d)<0
f=lambda x:5*x-2*x*x-(p+x)**2/(1+p)**2
assert Z0(f(sp.Integer(1))-2) and bern(sp.numer(sp.together(f(p/10))))>0; print('5 ok'); print('ALL EXACT CHECKS PASSED')
