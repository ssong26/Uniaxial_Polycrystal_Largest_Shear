"""Symbolic: for every uniaxial crystal the linear conditions (C^-1 - T)s=0 and T w=0 on compatible stresses, at the root g of the quadratic,
are solved by t0=1/g and rational t2,t4,t5 for arbitrary t1,t3,t6; and a 4x4 minor in (t0,t2,t4,t5) whose value is printed.  Exact."""
import sympy as sp, itertools, invariant_forms as X
R=sp.Rational; c12,c13,c33,c44,g=sp.symbols('c12 c13 c33 c44 g',positive=True); u=sp.symbols('u'); F=lambda e:sp.factor(sp.cancel(sp.together(e)))
eq=(3*c33+2*c44)*g**2+c44*(4*c13-c33)*g-c44*((7*u-5*c12)*c33-2*c13**2); c11=sp.solve(eq,u)[0]
C=X.crystal(c11,c12,c13,c33,c44).applyfunc(F); N2=sp.diag(*X.n2); n2=X.n2
Z=sp.Matrix([X.co(m) for m in(sp.diag(1,1,0),sp.diag(1,-1,0),X.E[5])]).T; W=X.K(Z,X.I5)
# stress in the layers: s = C(E_i + N q_i), strain e=E_i/g... : load stress E_i, G=g on D: layer strain = E_i/g + sym(e3 x b_i), traction continuous
Nz=X.Nz; Gi=sp.diag(0,*[1/g]*5)
b=(-(Nz.T*C*Nz).inv()*Nz.T*(C*Gi-sp.diag(*[0]+[n2[i] for i in range(1,6)]))).applyfunc(F)
strain=(Gi+Nz*b).applyfunc(F); stress=(N2.inv()*C*strain).applyfunc(F)      # columns: loads E_i (i>=1), coordinates in E_a
S=sp.Matrix([stress[a,i]*R(1,n2[i]) for a in range(6) for i in range(1,6)]); w=(S-X.v).applyfunc(F)
Es=sp.Matrix([strain[a,i]*R(1,n2[i]) for a in range(6) for i in range(1,6)])   # C^-1 s
assert all(F((Nz.T*N2*(stress-sp.diag(0,1,1,1,1,1)))[k,i])==0 for k in range(3) for i in range(1,6)); print('w e3 = 0: ok')
rhs=(X.Gram*Es).applyfunc(F); FS=[f*S for f in X.forms]; FW=[W.T*f*w for f in X.forms]
rows=[[F(FS[j][i]) for j in range(7)]+[rhs[i]] for i in range(30)]+[[F(FW[j][i]) for j in range(7)]+[sp.Integer(0)] for i in range(15)]
rows=[r for r in rows if any(x!=0 for x in r)]; seen=[]
for r in rows:
    if r not in seen: seen.append(r)
rows=seen; t=sp.symbols('t0:7'); print(len(rows),'equations')
sol=sp.solve([sum(r[j]*t[j] for j in range(7))-r[7] for r in rows],[t[0],t[2],t[4],t[5]],dict=True); assert len(sol)==1; sol=sol[0]
for k in sol: sol[k]=F(sol[k]); print(k,'=',sol[k])
assert all(F(sum(r[j]*sol.get(t[j],t[j]) for j in range(7))-r[7])==0 for r in rows) and sol[t[0]]==1/g; print('all equations solved')
N_=sp.Matrix([[r[j] for j in(0,2,4,5)] for r in rows]); best=None
for q in itertools.combinations(range(N_.shape[0]),4):
    D=F(N_.extract(list(q),range(4)).det(method='berkowitz'))
    if D!=0:
        n=len(str(D)); 
        if best is None or n<best[0]: best=(n,D)
print('simplest nonzero minor:',best[1])
p,d=sp.symbols('p d'); A=2*(p+d)**2/(5*d-2*d*d)-2-4*p; x33=(A+2+4*p)/3; x13=x33-1-p; s_=(3*A-4*x13-x33)/2
sub={c12:(s_-1)/2,c13:x13,c33:x33,c44:R(1,2),g:1-d}; print('minor on the family:',F(best[1].subs(sub,simultaneous=True)))
print('t4 on the family:',F(sol[t[4]].subs(sub,simultaneous=True)))
# formulas printed in the paper
l1=5*c44*(c12*c33-c13**2)-(3*c13+8*c33)*c44*g+(3*c33+2*c44)*g**2; l2=12*c44*(c12*c33-c13**2)-(10*c13+8*c33)*c44*g+(3*c33+2*c44)*g**2
l3=24*c44*(c12*c33-c13**2)-(34*c13-40*c33)*c44*g-5*(3*c33+2*c44)*g**2
assert F(best[1]-R(64,12005)*l1*l2*l3/(c33*c44*g)**3)==0 and F(sol[t[4]]-7*(c13*c44+c33*c44-c33*g+c44*g)/l1)==0
for k,l in((2,l3),(5,l2)): assert sp.denom(F(sol[t[k]]*l)).free_symbols==set() and sp.Poly(sp.numer(F(sol[t[k]])),t[6]).degree()==1
a1,a2,a3=5+6*p-d-2*p*d,5+4*p-3*d-2*p*d,15+11*p-10*d-6*p*d
assert F(best[1].subs(sub,simultaneous=True)+R(288,35)*d**3*a1*a2*a3/((1-d)**3*(p+d)**3))==0
print('ALL EXACT CHECKS PASSED')
