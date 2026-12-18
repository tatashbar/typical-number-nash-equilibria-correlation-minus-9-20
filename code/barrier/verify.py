"""Numerical generator for quartic sphere certificates.
Q polynomial coefficients x_i x_j x_k x_l, x=(1,u), |u|=1. See verify().
"""
from dataclasses import dataclass
import numpy as np
import scipy.linalg as sla
from functools import lru_cache
@dataclass
class Cert:
    margin:float
    gram:np.ndarray
    scale:float
    steps:int

class Sphere:
    def __init__(self,n,scale):
        self.n=n
        self.scale=scale
        self.i,self.j=np.triu_indices(n)
        self.d=np.where(self.i==self.j,1.,np.sqrt(2.))
        self.dd=np.outer(self.d,self.d)
        self.size=len(self.i)
        r=np.ones(n);r[0]=-1/scale**2
        self.r=r
        self.hdiag=1/(r@r+2*r[:,None]**2+2*r[None,:]**2)
        self.hv=r/(r@r+4*r*r)
        self.den=1+self.hv@r
        self.c=(1+scale**2)**2
        # Group equal monomials in one pass over quartic coefficients.
        self.ord=checker(n)
        g=self.ord
        self.hidx=g.idxg
        self.hn=len(g.inv)
        self.weights=g.inv[g.idxg]*self.dd.ravel()
        self.wwh=self.dd.ravel()
        ex=(self.i==0).astype(int)+(self.j==0).astype(int)
        self.draw=self.weights*float(scale)**(-(ex[:,None]+ex[None,:]).ravel())
        self.meanweights=np.zeros(self.hn)
        i,j=np.triu_indices(n)
        self.meanweights[g.idx.reshape([n]*4)[i,i,j,j]]=np.where(i==0,np.where(j==0,1.,1/(n-1)),np.where(i==j,3,1)/(n**2-1))
        diag=np.flatnonzero(self.i==self.j)
        self.diag=diag
        self.A=np.zeros(self.size);self.A[diag]=r
        self.view=self.hdiag[self.i,self.j]
        self.idgram=np.eye(self.size)/self.c
        odd=(self.i>n//2)^(self.j>n//2)
        self.odd=np.flatnonzero(odd)
        self.even=np.flatnonzero(~odd)
        self.ix1=np.ix_(self.odd,self.odd)
        self.ix2=np.ix_(self.even,self.even)
        self.ix12=np.ix_(self.odd,self.even)
        self.ix21=np.ix_(self.even,self.odd)
        # Fast sparse evaluation of R times a quadratic, symmetrized.
        self.mv=np.zeros_like(g.RM)
        for d in diag:
            ix=g.idxg.reshape((self.size,self.size))[d]
            self.mv[ix,np.arange(self.size)]=self.wwh.reshape(self.size,self.size)[d]*self.A[d]
        self.d1,self.t1=np.nonzero(self.mv)
        self.w1=self.mv[self.d1,self.t1]
    def sym(self,A):
        m=np.bincount(self.hidx,weights=A.ravel()*self.wwh,minlength=self.hn)
        return (self.weights*m[self.hidx]).reshape(A.shape)
    def proj(self,A):
        # Symmetrize then subtract the harmonic complement R times a quadratic.
        m=np.bincount(self.hidx,weights=A.ravel()*self.wwh,minlength=self.hn)
        v=(self.weights*m[self.hidx]).reshape(A.shape)
        tr=self.A@v
        M=6*self.view*tr
        M[self.diag]-=self.hv*(self.A@M/self.den)
        m-=np.bincount(self.d1,weights=self.w1*M[self.t1],minlength=self.hn)
        return (self.weights*m[self.hidx]).reshape(A.shape)
    def gram(self,Q):
        return (self.draw*np.bincount(self.ord.idx,weights=Q.ravel())[self.hidx]).reshape(self.size,self.size)
    def initial(self,Q,start=None):
        coeff=np.bincount(self.ord.idx,weights=-Q.ravel())
        a=(self.draw*coeff[self.hidx]).reshape(self.size,self.size)
        if start is not None and self.scale==start.scale:
            return start.gram+self.proj(a-start.gram)
        mean=coeff@self.meanweights
        g=self.idgram*mean
        return g+self.proj(a-g)
    def update(self,a,w):
        v,W=sla.eigh(a,check_finite=False,driver='evd')
        if v[0]>=w:
            return v[0],None
        j=np.searchsorted(v,w)
        return v[0],(W[:,:j]*(w-v[:j]))@W[:,:j].T
    def find(self,Q,target=0.,start=None,iters=15):
        g=self.initial(Q,start)
        target=max(1e-13,target)
        a=g;b=g;t=1;best=-np.inf
        parity=len(self.odd)>0 and np.max(np.abs(g[self.ix12]))<1e-12*np.max(np.abs(g))
        if parity:g[self.ix12]=0;g[self.ix21]=0
        w=target*1.3/self.c
        for k in range(iters+1):
            if parity:
                e0,d0=self.update(a[self.ix1],w)
                e1,d1=self.update(a[self.ix2],w)
                val=min(e0,e1)*self.c
                delta=np.zeros_like(a)
                if d0 is not None:delta[self.ix1]=d0
                if d1 is not None:delta[self.ix2]=d1
            else:
                val,delta=self.update(a,w);val*=self.c
            if val>best:ans=Cert(val,a,self.scale,k);best=val
            if val>=target or k>=iters:break
            new=a+delta-self.proj(delta)
            tt=(1+np.sqrt(1+4*t*t))*.5
            a=new+((t-1)/tt)*(new-b)
            b=new;t=tt
        return ans
@lru_cache(maxsize=8)
def solver(n,scale):
    return Sphere(n,scale)
def find(Q,target=0.,start=None,iters=15,scale=None):
    Q=np.asarray(Q,float);n=len(Q)
    if scale is None: scale=start.scale if start is not None else .5
    return solver(n,scale).find(Q,target,start,iters)
class Oracle:
    """Fast projection to sorted quartic monomials used only for checking."""
    def __init__(self,n):
        self.n=n
        self.i,self.j=np.triu_indices(n)
        d=len(self.i)
        self.d=d
        r=np.r_[1.,-np.ones(n-1)]
        # Each column of RM is (x0^2 - sum ui^2) times a monomial.
        sidx=np.indices([n]*4,dtype=np.int32).reshape(4,-1)
        sidx.sort(axis=0)
        uniq,self.idx,self.mult=np.unique(np.array([n**3,n**2,n,1])@sidx,return_inverse=True,return_counts=True)
        self.ng=len(uniq)
        self.idxg=self.idx.reshape([n]*4)[self.i[:,None],self.j[:,None],self.i[None,:],self.j[None,:]].ravel()
        self.RM=np.zeros((self.ng,d))
        p=self.idxg.reshape(d,d)[self.i==self.j]
        for t,sgn in enumerate(r):self.RM[p[t],np.arange(d)]=sgn
        self.drm=np.linalg.solve((self.RM.T/self.mult)@self.RM,self.RM.T/self.mult)
        self.inv=1/self.mult
        self.intweight=(24//self.mult).tolist()
    def trial(self,Q,c):
        G=c.gram;s=c.scale
        if not np.isfinite(c.margin) or not np.all(np.isfinite(G)): raise ValueError("Nonfinite search result.")
        d=np.where(self.i==self.j,1.,np.sqrt(2.))
        d[self.i==0]*=s;d[self.j==0]*=s
        mu=c.margin/(1+s*s)**2
        scale=max(abs(mu),np.max(np.abs(G)),1e-80)
        for eps in (1e-12,1e-10,1e-8,1e-5):
            try:
                a=mu-eps*scale
                L=sla.cholesky(G-a*np.eye(self.d),check_finite=False)
                break
            except np.linalg.LinAlgError:pass
        else:raise ValueError("Bad Gram margin")
        A=L*d
        val=a*(1+s*s)**2
        H=A.T@A
        v=-np.bincount(self.idx,weights=Q.ravel())-np.bincount(self.idxg,weights=H.ravel())
        v[0]-=val
        m=self.drm@v
        return float(val),A,m
    def verify(self,Q,trial):
        # The only trusted inputs to the checker are the supplied binary64 Q and the
        # problem dimension. All trial arrays are arbitrary, interpreted as exact.
        n=self.n
        if n>13:raise ValueError("Dimension above 13.")
        a,B,m=trial
        Q=np.asarray(Q,dtype=np.float64);B=np.asarray(B,dtype=np.float64)
        m=np.asarray(m,dtype=np.float64);a=float(a)
        if Q.shape!=(n,)*4 or B.shape!=(self.d,self.d) or m.shape!=(self.d,):raise ValueError("Bad shape")
        top=max(float(np.max(np.abs(Q))),abs(a),float(np.max(np.abs(m))),float(np.max(np.abs(B)))**2,1e-120)
        if not (top<=1e100):raise ValueError("Nonfinite or out of range")
        H=B.T@B
        diff=-np.bincount(self.idx,weights=Q.ravel())-np.bincount(self.idxg,weights=H.ravel())
        diff[0]-=a
        diff-=self.RM@m
        dist=float(np.sqrt(np.sum((diff*diff)*self.inv)))
        # Diagnostic only. Overall error includes residual norm and rounding allowances.
        if not np.isfinite(dist): raise ValueError("Invalid trial")
        return a-4.00000001*dist-4e-8*top
@lru_cache(maxsize=8)
def checker(n):
    return Oracle(n)
def trial(Q,cert):
    return checker(len(Q)).trial(np.asarray(Q,dtype=np.float64),cert)
def check(Q,abc):
    return checker(len(Q)).verify(Q,abc)
def verify(Q,cert):
    return check(Q,trial(Q,cert))
def check_int(Q,abc):
    """Entire check by fixed-point integer arithmetic. IEEE ties-to-even rounding.
    Inputs are read as binary64. Quantize the square-root factor to ~25 bits.
    No arithmetic of the search or formation of the factor is trusted.
    """
    from math import frexp,ldexp,isqrt
    n=len(Q); O=checker(n)
    if n>13:raise ValueError("Dimension above 13.")
    a,B,m=abc
    Q=np.asarray(Q,dtype=np.float64); B=np.asarray(B,dtype=np.float64)
    m=np.asarray(m,dtype=np.float64); a=float(a)
    if Q.shape!=(n,)*4 or B.shape!=(O.d,O.d) or m.shape!=(O.d,):raise ValueError("Bad shape")
    r=max(np.max(np.abs(Q)),abs(a),np.max(np.abs(m)))
    e1=frexp(np.max(np.abs(B)))[1]
    e2=frexp(r)[1]
    k=min(25-e1, (54-e2)//2, 90)
    if k<0:raise ValueError("Source tensor too large for fixed point.")
    def integers(v,k,limit):
        z=np.rint(np.ldexp(v,k))
        if not np.max(np.abs(z))<=2**limit:raise ValueError("Bad integer range")
        return z.astype(np.int64)
    C=integers(B,k,25)
    U=integers(Q,2*k,54); z=integers(m,2*k,54)
    a=int(integers(np.float64(a),2*k,54))
    H=np.einsum('ki,kj->ij',C,C)
    v=np.zeros(O.ng,np.int64)
    np.add.at(v,O.idx,U.ravel())
    np.add.at(v,O.idxg,H.ravel())
    v[0]+=a
    pair=O.idxg.reshape((O.d,O.d))[O.i==O.j]
    np.add.at(v,pair[0],z)
    for j in range(1,n): v[pair[j]]-=z
    norm2=sum(int(x)**2*w for x,w in zip(v,O.intweight))
    loss=4*(isqrt(norm2//24)+1)+2*n*n
    return float(np.nextafter(ldexp(float(a-loss),-2*k),-np.inf))

def verify_int(Q,cert):
    return check_int(Q,trial(Q,cert))
