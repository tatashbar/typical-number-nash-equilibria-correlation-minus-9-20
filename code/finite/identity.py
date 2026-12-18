"""Independent rational polynomial checks of the cancellations in the tree comparison.
This is a regression test for the formulas, not an interval proof on boxes."""
from fractions import Fraction as F
from random import Random
from math import comb
rng=Random(410081)
def choose():
    return F(rng.randrange(-23,24),17)
def eq(u,v):
    if u!=v:
        raise ArithmeticError((u,v))
r=F(-9,20)
A=F('1.4675')
d=F('-.28561')
L=A*d
C=L/(1+r)
sigma=F('1.22928')
for _ in range(256):
    x,y,o,b1,b2=[choose() for j in range(5)]
    b1,b2=b1*b1,b2*b2
    D=A+b1
    c=C+b1*d
    bp=A*b1/D
    bp2=A*b2/(A+b2)
    ap=A-bp2+(1-r*r)*C*C/A+D*d*d
    cost=ap*x*x+2*c*x*y+b1*y*y
    children=A*(y-o)**2+2*r*C*x*(y-o)+(bp2-(1-r*r)*C**2/A)*x*x
    eq(cost+children,A*x*x+2*C*x*o+bp*o*o+D*(y+d*x-A*o/D)**2)
    p=F(rng.randrange(10,70),100)
    al=F(rng.randrange(20,60),100)
    t,m,v=[choose() for j in range(3)]
    v=1+v*v
    V=1-al*al
    beta=p*t+(1-p)*m
    Z=al*t
    ell=al*(1-p)*(t-m)/V
    K=(1-p)*(v+(p-al**2)*(t-m)**2/V)
    B=p*t*t+(1-p)*(v+m*m)
    G=Z**2+(beta-al*Z)**2/V
    eq(B,K+G)
    eq(B+2*d*Z+d*d-(beta+d*al)**2,K+V*(d+ell)**2)
    D=sigma/K
    b=D-A
    cp=C+b*d
    ap=A-A*b/D+(1-r*r)*C*C/A+D*d*d
    eq(B-2+b/D-C*L/A**2+ap+2*cp*Z+b*B-A*al**2-D*(beta+d*al)**2,
       -1-A+sigma-C*L/A**2+(1-r*r)*C*C/A+A*V-2*r*C*Z+
       (1-A)*G+(A-1)*(A/sigma-1)*K+sigma*V*(d+ell)**2/K)
    # Distinct arbitrary two-point conditional laws on both rays.
    kx,ky=choose(),1+choose()**2
    u1,u2,j1,j2=[choose() for j in range(4)]
    w=kx/ky
    values=[(p/2,t+w*u1),(p/2,t+w*u2),((1-p)/2,j1),((1-p)/2,j2)]
    def avg(f):return sum(a*f(z) for a,z in values)
    e0=(u1+u2)/2
    mi=(j1+j2)/2
    va=(u1-u2)**2/4
    vi=(j1-j2)**2/4
    d0=t-mi
    cubic=p*(1-p)*(d0+w*e0)*((1-2*p)*(d0+w*e0)**2+3*(w*w*va-vi))
    bar=avg(lambda z:z)
    eq(cubic,avg(lambda z:(z-bar)**3))
    M=[avg(lambda z:(ky*(z-beta-w*al))**i) for i in range(7)]
    b=ky**2*(K+V*(w+ell)**2)
    diff=p*w*w*va+(1-p)*vi+p*(1-p)*(d0+w*e0)**2-K-V*(w+ell)**2
    delta=bar-beta-w*al
    eq(M[3]-3*b*M[1],ky**3*(cubic+delta*(3*diff+delta**2)))
    def normal_moment(n):
        return sum(comb(n,2*k)*M[n-2*k]*(1-b)**k*[1,1,3,15][k]
                   for k in range(n//2+1))
    eq(normal_moment(6)-6*normal_moment(4)+9*normal_moment(2),
       6+M[6]+(9-15*b)*M[4]+(18-54*b+45*b*b)*(M[2]-b)+b*b*(30*b-27))
print('PASS 256 rational cases for the tree square, side reduction and Hermite identities')
