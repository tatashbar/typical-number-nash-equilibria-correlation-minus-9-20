"""Uniform contraction for the affine-to-stationary path.
Uses stationary covariance identities and dyadic interval machinery.
Run in this folder with Python 3.10+.
"""
from common import *
from pathlib import Path
def stability(path):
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
    # E e Z1^T , E m Z1^T
    Zm=vs(mul(chi,a),mul(r,w));Zpsi=vs(mul(-lam,a),mul(th,w))
    B1=[vs(mul(x,Zm),mul(y,Zpsi)) for x,y in P]
    # Apply the hidden means product identities.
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

    # Second moment matrix of (X,Y,C) = (Var(x),Cov(x,y),Var(y)-1).
    product=[[XX,XZ,XC],[XZ,ZZ,ZC],[XC,ZC,CC]]
    def mm(A,B):
        return [mv(list(zip(*B)),row) for row in A]
    def add(*A):return [vs(*rows) for rows in zip(*A)]
    def mulm(t,A):return [mul(t,row) for row in A]
    def congr(A,S):return mm(mm(A,S),list(zip(*A)))
    def outer(a):return [[x*y for y in a]for x in a]
    def det(A):return A[0][0]*A[1][1]-A[1][0]*A[0][1]
    def assert_pd(A):
        check(A[0][0].l>0 and det(A).l>0)
    C1=mulm((1-I(r*r)).sqrt(),mm(P,[w,mul(chi,w)]))
    S=add(outer(ebar),congr(B1,eye(2)),congr(C1,eye(2)))
    R0=add(eye(2),mulm(-1,S))
    assert_pd(S);assert_pd(R0)
    print("Innovation Gram",R0)
    W=add(eye(2),mulm(5,R0))
    T=[[sandwich(W,a),r*sandwich(W,a,w)],[r*sandwich(W,a,w),sandwich(W,w)]]
    J=[[[ -th,1,0],[1,0,0]],[[th*th,-2*th,1],[-th,1,0]]]
    def product_mean(i,j):
        return sum(T[u][v]*sandwich(product,J[i][u],J[j][v]) for u in range(2)for v in range(2))
    full=congr(P,[[product_mean(i,j)for j in range(2)]for i in range(2)])
    linear=add(congr(B1,W),congr(C1,W))
    print('Linear map of W',linear);print('Full map of W',full)
    for E,base,minor,determinant in ((linear,mm(W,S),550,196),(full,W,385,18)):
        D=add(mulm(Q(95,100),base),mulm(-1,E))
        print('First minor and determinant',D[0][0],det(D))
        assert_pd(D)
        check((D[0][0]-Q(minor,1000)).l>0)
        check((det(D)-Q(determinant,1000)).l>0)
    print('PASS uniform contraction by endpoint tests, factor 0.95')
if __name__=='__main__':
    stability(Path(__file__).with_name('r2_anchor.txt'))
