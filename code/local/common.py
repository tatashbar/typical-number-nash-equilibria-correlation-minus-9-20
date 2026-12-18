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
    def quadratic(x,sgn,details=False,freeze=0):
        al,be=list(x[:2]),list(x[2:4]);ga=x[4]
        dp,uk=(x[5],0) if sgn==1 else (0,x[5])
        mult=list(x[6:13]);ts=x[13];uk+=x[14] if sgn==1 else 0
        U,G,H,b=mult[:2],mult[2:4],mult[4:6],mult[6]
        v=vs(be,mul(sgn,mv(B1,al)),mul(-ga,ebar))
        base=((L2-1)*dot(al,al)+dot(be,be)-2*th*dot(al,be)-ga*ga
          +dp*dp/(2*p) - uk*uk*(1+sgn/r)
          +2*uk*(em*ga-sgn*dot(Zm,al)-dot(D,al)-dot(a,be))
          -2*(dot(U,al)+dot(G,v)+sgn*dot(H,be)+b*dp))
        ud=mv(list(zip(*P)),vs(U,mul(th,G)))
        gae=mv(list(zip(*P)),G)
        ar=mul(sgn,al)+[0,0];dr=vs([0,0]+list(H),mul(-freeze,ar))
        coeff=vs(mul(freeze*ga,d),mul(ts,d2),mul(-ga,ax),mul(uk,vs(mul(nu,d),mul(-1,cd))),
          mul(ud[0],md),mul(ud[1],yd),mul(gae[0],ma),mul(gae[1],ya),mul(b,jj),
          mul(dot(dr,cz),cd),mul(dot(dr,hz),hd),mul(dot(ar,cz),ca),mul(dot(ar,hz),ha))
        if details==2:return coeff,dr,ar
        var=(sandwich(R,coeff)+sandwich(K,dr)+(1-lam)*sandwich(K,ar)
             +2*chi*sandwich(K,ar,dr))
        return (base,var) if details else base+var
    def covariance(A,B):
        coef,d1,a1=A; coe2,d2,a2=B
        return sandwich(R,coef,coe2)+sandwich(K,d1,d2)+(1-lam)*sandwich(K,a1,a2)+chi*(sandwich(K,a1,d2)+sandwich(K,a2,d1))
    return quadratic,covariance
