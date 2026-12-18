"""Exact symbolic verification of the five-qubit two-excitation result.
Requires SymPy. See science/05-local-phase-optimum.md for exhaustiveness proof.
"""
from itertools import combinations, permutations
import sympy as s
R=s.Rational
c,k,h,v,w=s.symbols('c k h v w',real=True)
g=4*c**3+15*c**2+18*c+3
K=2*(c+2)*(c*c+c+3)/(2*c+3)
P=(1+4*c)**2; Q=(4*c*c+4*c+2)**2
M=100-25*k; L=4-9*k
Pt=25+20*h; Qt=100+120*h+30*h*h
def eq(x,y=0):
    assert s.cancel(x-y)==0, (x,y)
def atoms(points):
    return s.Matrix([[1,p,q] for p,q in points]).T
target=s.Matrix([1,Pt,Qt]); h0=R(9,16)
sets=list(map(set,combinations(range(5),2)))
assert [sum(len(X^Y)==a for X in sets for Y in sets) for a in (0,2,4)]==[10,60,30]
N=s.Matrix([[int(j in X) for j in range(5)] for X in sets])
assert N.T*N==3*s.eye(5)+s.ones(5)
assert (N*N.T-2*s.eye(10)).eigenvals()=={6:1,1:4,-2:5}
r=1+h
lam=(1+6*r+3*r*r,1+r-2*r*r,1-2*r+r*r)
allcost=(lam[0]-4*lam[1]+5*lam[2])/10
eq(allcost,1+R(12,5)*h+R(8,5)*h*h)
assert allcost.subs(h,h0)==R(457,160)
realpts=[(25,100),(9,4),(1,4)]
wr=s.Matrix([1+R(5,4)*h+R(5,16)*h*h,-R(5,4)*h-R(15,16)*h*h,R(5,8)*h*h])
for x in atoms(realpts)*wr-target:eq(x)
assert [1-R(p,4)+R(q,16) for p,q in realpts]==[1,-1,1]
realcost=wr[0]-wr[1]+wr[2]
eq(realcost,1+R(5,2)*h+R(15,8)*h*h)
assert realcost.subs(h,h0)==R(6143,2048)
# Exact permutation twirl of proposed middle mask, in Q[omega].
o=s.symbols('omega')
def red(x):return s.rem(s.expand(x),o*o+o+1,o)
def conj(x):return red(x.subs(o,o*o))
z=list(map(s.sympify,(1,1,o,-1,o*o)))
assert red(sum(z))==0
assert red(sum(z[i]*z[j] for i,j in combinations(range(5),2)))==-1
for X,Y,a in [({0,1},{0,2},R(-1,4)),({0,1},{2,3},R(1,5))]:
    vals=[red(s.prod(zz[j] for j in X)*conj(s.prod(zz[j] for j in Y))) for zz in permutations(z)]
    avg=red(sum(vals)/len(vals))
    assert avg==conj(avg)==a
oldpts=[(25,100),(0,1),(9,4)]
wo=atoms(oldpts).inv()*target.subs(h,h0)
assert wo==s.Matrix([R(62941,34816),R(405,2176),-R(34605,34816)])
oldcost=sum(abs(x) for x in wo)
assert oldcost==R(52013,17408)
def olddual(p,q):return (383-99*p+25*q)/408
assert [olddual(R(p),R(q)) for p,q in oldpts]==[1,1,-1]
assert olddual(R(0),R(25,16))==1+R(225,6528)>1
# All-phase upper envelope and rigorous rational bounds.
eq((100-Q)/(25-P),K)
eq(s.diff(K,c),2*g/(2*c+3)**2)
eq(s.rem(s.together(K-(2+3*(1+c)**2)).as_numer_denom()[0], g, c))
x=s.symbols('x', real=True)
f=(4*x*x+4*x+2)**2-K*(1+4*x)**2
upper_factor=16*(x-1)*(x-c)**2*(x+3+2*c)
eq(s.rem(s.together(f-(100-25*K)-upper_factor).as_numer_denom()[0], g, c))
eq(s.diff(g,c),6*(2*c+3)*(c+1))
assert g.subs(c,-R(1,4))<0<g.subs(c,0)
eq(K,(1+1/(2*c+3))*(c*c+c+3))
kl=R(33,10); ku=K.subs(c,-R(1,5))
assert ku==R(1278,325)
assert 3<kl<ku<4
assert 100-25*ku==R(22,13)>kl/(kl-1)==R(33,23)
assert 4-kl<R(22,13) and 4-9*kl<0
assert R(4,3)*R(45,16)==R(15,4)>R(117,32)
# Four-root stationary value; two three-root multiplicity families.
A=1/(1-k); B=k/(1-k)
eq(B,A-1);eq(B,k*A);eq(B*B-k*A*A,k/(k-1))
A=3+2*c*w; B=3+6*c*w+w*w
F=B*B.subs(w,1/w)-k*A*A.subs(w,1/w)
F31=L+(36-4*k)*c*c+12*(4-k)*c*v+12*v*v
eq(F,F31.subs(v,(w+1/w)/2));assert 20*12-6**2>0
eq(F31.subs({c:1,v:1}),M);eq(F31.subs({c:1,v:-1}),4-k)
A=1+4*c*w; B=4*c*w+(4*c*c+2)*w*w
F=B*B.subs(w,1/w)-k*A*A.subs(w,1/w)
F22=(4*c*c+2)**2+16*c*c-k*(1+16*c*c)+(8*c*(4*c*c+2)-8*k*c)*v
eq(F,F22.subs(v,(w+1/w)/2))
f=Q-k*P
eq(F22.subs(v,1),f);eq(F22.subs(v,-1),f.subs(c,-c))
br=2*c*c*(c+1)+2*c+k*(1-2*c)
eq(f-L,8*(c+1)*br)
eq(br.subs(k,3),2*c*c*(c+1)+3-4*c)
eq(br.subs(k,4),2*((c-1)**2*(c+3)+2*c-1))
# Dual contacts and primal identity for all h.
def dual(p,q,j=k):
    return (2*(q-j*p)-(100-25*j)-(4-9*j))/(96-16*j)
eq(dual(25,100),1);eq(dual(9,4),-1);eq(dual(P,Q,K),1)
neg=R(5,4)*h+15*h*h/(8*(6-k))
wB=30*h*h/((6-k)*(25-P))
wA=1+neg-wB; wC=-neg
for x in atoms([(25,100),(P,Q),(9,4)])*s.Matrix([wA,wB,wC])-target:
    eq(x.subs(k,K))
cost=1+2*neg
eq(dual(Pt,Qt),cost)
eq(cost,1+R(5,2)*h+15*h*h/(4*(6-k)))
eq(cost.subs(h,h0),(15999-2464*k)/(1024*(6-k)))
assert cost.subs({h:h0,k:ku})<oldcost
# Isolate the root using exact rational bisection; print approximations only.
lo,hi=-R(1,4),R(0)
for _ in range(160):
    mid=(lo+hi)/2; val=g.subs(c,mid)
    assert val!=0
    if val<0:lo=mid
    else:hi=mid
assert g.subs(c,lo)<0<g.subs(c,hi)
cn=((lo+hi)/2).evalf(45)
kn=K.subs(c,cn).evalf(40)
print('Exact combinatorial, rational, symbolic identity and root-bracket checks passed.')
print('c_* =',cn.evalf(25))
print('kappa =',kn.evalf(25))
print('P_* =',P.subs(c,cn).evalf(25))
print('Q_* =',Q.subs(c,cn).evalf(25))
print('unrestricted =',allcost.subs(h,h0))
print('real =',realcost.subs(h,h0))
print('proposed =',oldcost)
for label,x in zip(('w_A','w_B','w_C','local optimum'),(wA,wB,wC,cost)):
    print(label,'=',x.subs({h:h0,k:kn,c:cn}).evalf(25))
