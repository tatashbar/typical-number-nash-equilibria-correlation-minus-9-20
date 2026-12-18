#!/usr/bin/env python3
"""Stationary quadratic comparison. Python standard library only.
r2_anchor.txt is the first 85 rows of results/dual/dual_intervals.txt in the package of the
payoff-correlation text (public version 1.2).
All numbers in this proof use outward dyadic intervals or exact rationals."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import sys
def check(x):
    if not x: raise ArithmeticError('failed check')
S=1<<60
class I:
    def __init__(self,a,b=None):
        if isinstance(a,I):self.l,self.h=a.l,a.h
        else:self.l,self.h=(Q(a)*S).__floor__(),(Q(a if b is None else b)*S).__ceil__()
        check(self.l<=self.h)
    def __neg__(self):return raw(-self.h,-self.l)
    def __add__(self,y):
        y=I(y);return raw(self.l+y.l,self.h+y.h)
    __radd__=__add__
    def __sub__(self,y):return self+(-I(y))
    def __rsub__(self,y):return I(y)-self
    def __mul__(self,y):
        y=I(y);l,h=self.l,self.h;v,w=y.l,y.h
        a=l*v,l*w,h*v,h*w
        return raw(min(a)//S,-((-max(a))//S))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=I(y);check(y.l>0)
        return self*raw(S*S//y.h,-((-S*S)//y.l))
    def __rtruediv__(self,y):return I(y)/self
    def sqrt(self):
        check(self.l>0)
        return raw(isqrt(S*self.l),isqrt(S*self.h)+1)
    def mid(self):return Q(self.l+self.h,2*S)
    def rad(self):return Q(self.h-self.l,2*S)
    def __repr__(self):return '[%.9g,%.9g]'%(self.l/S,self.h/S)
def raw(l,h):
    a=I.__new__(I);a.l=l;a.h=h;check(l<=h);return a
def dot(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def mul(t,v):return [t*x for x in v]
def vs(*vv):return [sum(col) for col in zip(*vv,strict=True)]
def mv(M,v):return [dot(r,v) for r in M]
def eye(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def sandwich(M,x,y=None):return dot(x,mv(M,x if y is None else y))
def pivots(M):
    a=[[x.mid()-(sum(t.rad() for t in row) if i==j else 0)
        for j,x in enumerate(row)] for i,row in enumerate(M)]
    ps=[]
    while a:
        p=a[0][0];ps.append(p);check(p>0)
        a=[[e-x*b/p for e,b in zip(r[1:],a[0][1:])] for r,x in [(v,v[0]) for v in a[1:]]]
    return min(ps)
def matrix(f,n):
    q=eye(n);diag=[f(x) for x in q]
    return [[diag[i] if i==j else (f(vs(x,y))-diag[i]-diag[j])/2
             for j,y in enumerate(q)] for i,x in enumerate(q)]
def anchor(path):
    rows=iter(Path(path).read_text(encoding='ascii').splitlines())
    check(next(rows)=='anchor -9 20')
    def get(key):
        tag,l,u=next(rows).split();check(key==tag)
        return I(float.fromhex(l),float.fromhex(u))
    data=[get('bbox') for _ in range(6)]
    R=eye(12)
    for i in range(12):
        for j in range(i,12):
            R[i][j]=R[j][i]=get('cov')
    return data,R
def setup(path):
    (s,t,nu,lam,chi,eta),R=anchor(path)
    r=Q(-9,20);mu=lam*t*t;q=s*s;th=r*chi;L2=lam+th*th
    p=lam*(1+q-t*t)-th*(chi+2*eta);z=(1+r)*chi
    a=[s,I(0)];w=[eta/s,(mu-eta*eta/q).sqrt()];D=vs(w,mul(th,a))
    # s,t,nu,lambda,chi,eta -> orthonormal e=P(m,psi)
    P=[[1/s,0],[-w[0]/s/w[1],1/w[1]]]
    em=(z+(1+r)*(chi*q+eta))/nu
    eb=nu-th*em
    ebar=mv(P,[em,I(0)])
    # moments of the slack times c,h,m,psi
    bc=-q-(-lam*q+chi*r*eta)-th*(chi*q+r*eta)
    bh=-r*eta-(-lam*r*eta+chi*mu)-th*(chi*r*eta+mu)
    bm=z
    by= -(-lam*q+chi*r*eta)-mu-th*eta
    # adjoin inactive scaling identity U=Z^2-(nu-c)Z-(1-J)
    row=[0]*4+[-bc,-bh,-bm,-by,0,z,2*(1-lam+th*chi),0]
    R=[v+[j] for v,j in zip(R,row)]+[row+[2*(1-p)+nu*eb-bc]]
    cd,hd,md,yd,ca,ha,ma,ya,d2,da,a2,jj,uu=eye(13)
    d=mul(1/nu,vs(da,mul(th,d2),cd,yd,mul(2*th,md),ma))
    y=mul(1/nu,vs(a2,mul(2*th,da),mul(th*th,d2),ca,mul(th,cd),
         mul(2,ya),mul(2*th,yd),mul(2*th,ma),mul(2*th*th,md),jj,mul(-1,uu)))
    ax=vs(y,mul(-th,d))
    # Z1,Z2 jointly Gaussian. Circles indexed by c,h, residual covariance K.
    Zc=a+mul(r,a);Zh=mul(r,w)+w;det=q*mu-r*r*eta*eta
    cz=mul(1/det,vs(mul(mu,Zc),mul(-r*eta,Zh)))
    hz=mul(1/det,vs(mul(-r*eta,Zc),mul(q,Zh)))
    K=[[I(int(i==k)+r*int(abs(i-k)==2))-cz[i]*Zc[k]-hz[i]*Zh[k]
        for k in range(4)] for i in range(4)]
    # E e Z1^T , E m Z1^T
    Zm=vs(mul(chi,a),mul(r,w));Zpsi=vs(mul(-lam,a),mul(th,w))
    B1=[vs(mul(x,Zm),mul(y,Zpsi)) for x,y in P]
    # Hidden means: certify a separate positive covariance map.
    # Feature order (1,c,h,m,psi).  Columns d and y are centered X and Y.
    f0,fc,fh,fm,fs=eye(5)
    fB=vs(mul(nu,f0),mul(-1,fc));fb=vs(fB,mul(-th,fm),mul(-1,fs))
    fL=vs(fh,mul(th,fB))
    fd=[d,cd,hd,md,yd]
    fy=[y,vs(ca,mul(th,cd)),vs(ha,mul(th,hd)),vs(ma,mul(th,md)),vs(ya,mul(th,yd))]
    Gram=[[1,0,0,em,0],[0,q,r*eta,chi*q+r*eta,-lam*q+chi*r*eta],
          [0,r*eta,mu,chi*r*eta+mu,-lam*r*eta+chi*mu],
          [em,chi*q+r*eta,chi*r*eta+mu,q,eta],[0,-lam*q+chi*r*eta,-lam*r*eta+chi*mu,eta,mu]]
    def cen(HG,f):return mv(list(zip(*HG)),f)
    def X(f,g):return sandwich(R,cen(fd,f),cen(fd,g))
    def Z(f,g):return sandwich(R,cen(fd,f),cen(fy,g))
    def C(f,g):return sandwich(R,cen(fy,f),cen(fy,g))-sandwich(Gram,f,g)
    y2=vs(a2,mul(2*th,da),mul(th*th,d2))
    PX=1-sandwich(R,jj,vs(d2,md))
    PC=-p-sandwich(R,jj,vs(y2,mul(-1,cen(fy,fb))))
    XX=(PX+X(fL,fm))/L2-X(fm,fm)
    XZ=X(fm,fb);ZZ=Z(fm,fb);ZC=C(fm,fb)
    XC=-PX+X(fb,vs(fB,mul(-1,fb)))
    CC=-PC+C(fb,vs(fB,mul(-1,fb)))
    J=[[ZZ,2*r*XZ,XX],
       [ZC-z*ZZ,r*(XC+ZZ-2*z*XZ),XZ-z*XX],
       [CC-2*z*ZC+z*z*ZZ,2*r*(ZC-z*XC-z*ZZ+z*z*XZ),ZZ-2*z*XZ+z*z*XX]]
    print('Hidden-mean covariance map',J)
    W0=[7,-2,3]
    v1,v2,v3=vs(mul(Q(95,100),W0),mul(-1,mv(J,W0)))
    print('hidden covariance 0.95 W-B(W):',v1,v2,v3)
    check(v1.l>0 and (v1*v3-v2*v2).l>0)
    # linear multiplier matrices divided by 1000
    plus=[[1412,953,660,-1731,255,-2292],[1333,1616,502,-2243,-38,-1558],
          [3433,-104,6636,-1778,-3812,-4383],[-1482,-687,-1487,3010,909,-234],
          [920,249,1543,-638,-39,-868],[-1939,-1560,-928,3377,27,2811],
          [-4224,-1054,-5251,2577,3815,12174]]
    minus=[[2329,1181,-1054,2492,255,-89],[801,1672,-85,1731,-38,-451],
           [-3827,521,6369,-1382,-3812,205],[2243,175,-1673,4255,909,-161],
           [794,338,-1276,824,-39,-127],[-2284,-2414,533,-4622,27,331],
           [-359,-2062,-3515,-3045,3815,-694]]
    def quadratic(x,sgn,details=False):
        al,be=x[:2],x[2:4];ga=x[4]
        dp,uk=(x[5],0) if sgn==1 else (0,x[5])
        T=plus if sgn==1 else minus
        mult=mul(Q(1,1000),mv(T,x))
        U,G,H,b=mult[:2],mult[2:4],mult[4:6],mult[6]
        v=vs(be,mul(sgn,mv(B1,al)),mul(-ga,ebar))
        base=((L2-1)*dot(al,al)+dot(be,be)-2*th*dot(al,be)-ga*ga
          +dp*dp/(2*p) - uk*uk*(1-1/r)
          +2*uk*(em*ga-sgn*dot(Zm,al)-dot(D,al)-dot(a,be))
          -2*(dot(U,al)+dot(G,v)+sgn*dot(H,be)+b*dp))
        ud=mv(list(zip(*P)),vs(U,mul(th,G)))
        gae=mv(list(zip(*P)),G)
        ar=mul(sgn,al)+[0,0];dr=[0,0]+H
        coeff=vs(mul(-ga,ax),mul(uk,vs(mul(nu,d),mul(-1,cd))),
          mul(ud[0],md),mul(ud[1],yd),mul(gae[0],ma),mul(gae[1],ya),mul(b,jj),
          mul(dot(dr,cz),cd),mul(dot(dr,hz),hd),mul(dot(ar,cz),ca),mul(dot(ar,hz),ha))
        var=(sandwich(R,coeff)+sandwich(K,dr)+(1-lam)*sandwich(K,ar)
             +2*chi*sandwich(K,ar,dr))
        return (base,var) if details else base+var
    return quadratic,plus,minus
def run(path):
    q,plus,minus=setup(path)
    for sg,T in [(1,plus),(-1,minus)]:
        G=matrix(lambda x:-q(x,sg,True)[0],6)
        H=matrix(lambda x:-q(x,sg)+Q(35,1000)*q(x,sg,True)[0],6)
        def compare(M,N):
            return pivots([[M[i][j]-N[i][j] for j in range(6)] for i in range(6)])
        def outer(a):return [[x*y for y in a] for x in a]
        def diag(t):return [[t*x for x in row] for row in eye(6)]
        def scale(M,t):return [[t*x for x in row] for row in M]
        pmin=pivots(H)
        print('mode',sg,'negative base above 1/2, below 50; scaled gap pivot x1e6 above',int(10**6*pmin))
        check(pmin>Q(3,100))
        compare(G,diag(Q(1,2)));compare(diag(Q(50)),G)
        caps=[9,9,18,14,9,13,26]
        for row,c in zip(T,caps):
            compare(scale(G,Q(c*c,100)),outer(mul(Q(1,1000),row)))
        print('Mode',sg,'linear multiplier norms below',[str(Q(c,10)) for c in caps])
    print('PASS: both 6 by 6 mode checks, multiplier bounds, stationary anchor at -9/20')
if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('r2_anchor.txt'))
