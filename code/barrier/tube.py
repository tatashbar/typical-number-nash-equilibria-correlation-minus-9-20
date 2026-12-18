"""First-order interval jets, coordinate |h| <= 1."""
import numpy as np
import itertools,math
from pathlib import Path
np.seterr(invalid='raise',over='raise',divide='raise',under='ignore')
ep=2.e-13
tiny=1.e-250
def pad(r): return r*(1+ep)+tiny
def asjet(x):
    return x if isinstance(x,J) else J(x)
def pack(xs,func=np.stack):
    v=[asjet(x).parts for x in xs]
    return J(*(func(i) for i in zip(*v)))
def rows(*xs):return pack(xs,np.vstack)
class J:
    __array_priority__=1000
    def __init__(self,a,b=None,r=None):
        self.a=a=np.asarray(a,dtype=float)
        self.b=np.zeros_like(a) if b is None else np.asarray(b,dtype=float)
        self.r=np.zeros_like(a) if r is None else np.asarray(r,dtype=float)
        self.parts=self.a,self.b,self.r
    @property
    def T(self):return J(*(v.T for v in self.parts))
    def __getitem__(self,i):return J(*(v[i] for v in self.parts))
    def reshape(self,*s):return J(*(v.reshape(*s) for v in self.parts))
    def __neg__(self):return J(-self.a,-self.b,self.r)
    def __add__(self,y):
        a,b,r=self.parts;c,d,s=asjet(y).parts
        return J(a+c,b+d,pad(r+s+ep*(abs(a)+abs(c)+abs(b)+abs(d))))
    __radd__=__add__
    def __sub__(self,y):return self+(-asjet(y))
    def __rsub__(self,y):return asjet(y)+(-self)
    def product(self,y,f):
        a,b,r=self.parts;c,d,s=asjet(y).parts
        aa,bb,cc,dd=abs(a),abs(b),abs(c),abs(d)
        rem=f(bb,dd)+f(r,cc+dd)+f(aa+bb+r,s)
        return J(f(a,c),f(a,d)+f(b,c),pad(rem+ep*f(aa+bb,cc+dd)))
    def __mul__(self,y):return self.product(y,np.multiply)
    __rmul__=__mul__
    def __matmul__(self,y):return self.product(y,np.matmul)
    def __rmatmul__(self,y):return asjet(y)@self
    def unary(self,sqrt):
        a,b,r=self.parts
        q=pad(abs(b)+r)
        low=(a-q)*(1-ep)-tiny
        assert (low>1.e-6).all()
        if sqrt:
            m=np.sqrt(a);d=.5/m;c=.125/(low*np.sqrt(low))
        else:
            m=1/a;d=-m*m;c=m*m/low
        return J(m,d*b,pad(c*q*q+abs(d)*r+ep*(m+abs(d*b))))
    def __truediv__(self,y):return self*asjet(y).unary(False)
    def __rtruediv__(self,y):return asjet(y)*self.unary(False)
    def __pow__(self,n):
        assert type(n)==int and n>0
        return self if n==1 else self*(self**(n-1))
def sqrt(v):return v.unary(True)
def op(*xs):
    t=asjet(xs[0])
    for x in xs[1:]:t=t.product(x,np.multiply.outer)
    return t
def span(x):
    a,b,r=x.parts
    def bounds(m):
        u=m[0];v=np.linalg.norm(m[1:])
        return [u-v,u+v]
    l1,h1=bounds(a-b); l2,h2=bounds(a+b)
    er=1e-100+pad(r[0]+np.linalg.norm(r[1:])+ep*(np.linalg.norm(a)+np.linalg.norm(b)))
    return (min(0.,min(l1,l2)-2*er),max(0.,max(h1,h2)+2*er))
def cap(x):return max(map(abs,span(x)))
def transform(q,m):
    for j in range(4):
        dims=q.a.shape
        z=q.reshape(dims[0],-1).T@m
        q=z.reshape(*dims[1:],13)
    return q
def det(M):return M[0,0]*M[1,1]-M[0,1]*M[1,0]
def ET(t):
    g=np.eye(2)-(1-t*t)*RB
    d=sqrt(det(g));n=sqrt(g[0,0]+g[1,1]+2*d)
    W=rows(pack([g[1,1]+d,-g[0,1]]),pack([-g[1,0],g[0,0]+d]))/(d*n)
    return W,W@(np.eye(2)-(1-t)*RB)
# These intervals contain the six root intervals printed by table.cpp.
s,t0,nu,lam,chi,eta=[J(v,0.,1e-10) for v in
    [.75689526137,.48312408085,.76304775750,.16978387792,.52413578897,-.03465272999]]
r=-J(9)/20; R=sqrt(1-r*r);mu=lam*t0*t0;q=s*s;th=r*chi;L2=lam+th*th;L=sqrt(L2)
p=lam*(1+q-t0*t0)-th*(chi+2*eta)
a=pack([s,0]);w=pack([eta/s,sqrt(mu-eta*eta/q)]);D=w+th*a
em=(1+r)*(chi+chi*q+eta)/nu
Zm=chi*a+r*w;Zpsi=-lam*a+th*w
A0=rows(pack([1/s,0]),pack([-w[0]/s/w[1],1/w[1]]))
B1=A0@rows(Zm,Zpsi);ebar=A0@pack([em,0])
C1=R*A0@rows(w,chi*w)
RB=np.eye(2)-op(ebar,ebar)-B1@B1.T-C1@C1.T
N=nu*em-Zm@a
o,x,y,mes,ps,z3,z4=np.eye(7)
a0=w[0]*R/sqrt(mu-r*r*w[0]**2);b0=w[1]/sqrt(mu-r*r*w[0]**2)
Z1=rows(x,r*(b0*y-a0*z3)+R*z4);Z2=rows(r*x+R*(a0*y+b0*z3),b0*y-a0*z3)
B=nu*o-s*x
lin=op(ebar,o)+B1@Z1+C1@(Z2-r*Z1)/R
ef=A0@rows(s*mes,J(ps)/5)
c=np.eye(13)[0];o2=np.outer(c,c)
def pows(n):return [(i,j) for i in range(n+1) for j in range(n+1-i)]
def loadtab(filename):
 F=np.zeros((58,7,7,7,7));Fr=F.copy()
 for row in open(filename):
  j,*ii,l,h=row.split();ind=list(map(int,ii));l=float(l);h=float(h)
  for pp in set(itertools.permutations(ind)):
   F[(int(j),)+pp]=(l+h)/2;Fr[(int(j),)+pp]=(h-l)*.5
 for X in [F,Fr]:
  for idx in itertools.product(range(7),repeat=4):
   if max(idx)<5:continue
   i=idx.count(5);j=idx.count(6)
   if i%2+j%2:continue
   X[(slice(None),)+idx]=X[(slice(None),)+tuple(k if k<5 else 0 for k in idx)]*(3 if max(i,j)==4 else 1)
 return F,Fr
def sy(A):
 return sum(A.transpose(i) for i in itertools.permutations(range(A.ndim)))/math.factorial(A.ndim)
def tensor(F,pos=False):
 # Fixed part of the bound, with constant, two 7-vector tilts and the activity multiplier.
 H=[np.zeros([16]*4) for j in range(5)]
 def add(deg,v,co,j):
  v+= (4-len(v))*'c'
  ids={'x':slice(0,7),'y':slice(7,14),'k':14,'c':15}
  H[deg][tuple(ids[i]for i in v)]+=(abs(co) if pos else co)*F[j][tuple(slice(None) if i in 'xy' else 0 for i in v)]
 def addL(d,s,co,j,m):
  for l,(i,b) in enumerate(pows(m)):
   add(d,s+'x'*i+'y'*b+'k'*(m-i-b),co*math.comb(m,i)*math.comb(m-i,b)*(-1)**b,j+(pows(4).index((i,b)) if j==29 else l))
 add(2,'xx',.5,0);add(2,'yy',.5,1);addL(2,'',.5,2,2)
 add(3,'xxx',1/6,8);add(3,'yyy',1/6,9)
 addL(3,'xx',.5,10,1);addL(3,'yy',-.5,13,1);addL(3,'',1/6,16,3)
 for j,c in enumerate('xy'):
  add(4,c*4,1/200,26+j);add(4,c*4,1/40,28);addL(4,c*2,1/40,2,2)
 addL(4,'',1/576,29,4)
 return [sy(t)for t in H[2:]]
def sixload(filename):
 U=np.zeros([6]+[7]*6)
 V=U.copy()
 for line in open(filename):
  i,*tt,lo,hi=line.split()
  for pp in set(itertools.permutations(map(int,tt))):
   idx=(int(i),)+pp
   U[idx]=(float(lo)+float(hi))/2;V[idx]=(float(hi)-float(lo))/2
 for idx in itertools.product(range(7),repeat=6):
  if max(idx)<5:continue
  i=idx.count(5);j=idx.count(6)
  if (i%2+j%2):continue
  for z in [U,V]:z[(slice(None),)+idx]=z[(slice(None),)+tuple(k if k<5 else 0 for k in idx)]*[1,1,3,15][i//2]*[1,1,3,15][j//2]
 return U,V
base=Path(__file__).resolve().parent
mdir=base.parent/'moments'
def table(fn,reader):
    mid,radius=reader(mdir/fn)
    return J(mid,None,pad(radius+ep*abs(mid)))
F=table('table.txt',loadtab)
S=table('sixth.txt',sixload).reshape(-1,49)
T=J(sum(tensor(F.a)),None,pad(sum(tensor(F.r+ep*abs(F.a),True))))
weights=J(np.array([2.5]+12*[5/3]),None,np.full(13,1e-14))
def newt(M):
    # Add the variance-dependent terms of the quartic majorant.
    H=J(np.zeros((16,)*4))
    def add(key,value):
        result=H[key]+value
        for out,z in zip(H.parts,result.parts):out[key]=z
    for i in range(2):
        sid=slice(i*7,i*7+7)
        A=(M[sid]*weights)@M[sid].T
        T6=(S@A.reshape(-1)).reshape(6,7,7,7,7)
        eps=J(7)/10;C=J(7)/5
        gg=(1+eps)*F[44+i]/32+(1+1/eps)*T6[0]/3200
        ww=(J(241)/10000)*(F[46+i*6:52+i*6]+(C/20)*F[[29,30,31,34,35,38]]+T6/(C*20))
        add((sid,sid,sid,sid),gg)
        add((sid,sid,14,14),ww[0,:,:,0,0])
        add((sid,sid,slice(7),slice(7)),ww[5])
        add((sid,sid,slice(7,14),slice(7,14)),ww[2])
        add((sid,sid,slice(7),14),2*ww[3,:,:,:,0])
        add((sid,sid,slice(7,14),14),-2*ww[1,:,:,:,0])
        add((sid,sid,slice(7),slice(7,14)),-2*ww[4])
    return T+H
def mat(t,ce):
 W,h=ET(t); E=W@((1-t)*lin+t*ef)
 Bp=W@B1; eb=W@ebar
 dp=ce[0,5];v=ce[0,14];zeta=ce[1,5]
 dmax=cap(dp);assert dmax<.30 and p.a-p.r>.30
 q2=op(dp,dp)/(2*p)-op(v,v)*(1-J(20)/9)-op(zeta,zeta)*(1+J(20)/9)
 q3=-op(dp,dp,dp)/(6*p*p)
 q4=op(dp,dp,dp,dp)/(12*p**3*(1-dmax/p))
 both=op(o2,q2)+op(c,q3)+q4
 outs=[]
 for sg in (1,-1):
  I=ce[0]+sg*ce[1];al=I[:2];be=I[2:4];ga=I[4];U=I[6:8];G=I[8:10];H=I[10:12];k=I[12];f=I[13];u=I[14]
  alj=ce[0,:2]-sg*ce[1,:2];bej=ce[0,2:4]-sg*ce[1,2:4]
  dt=em*ga-Zm@alj
  lt=op(ga,o)-alj.T@Z1
  hh=u-th*f
  ax=(th*lt+op(hh,B)+U.T@E+H.T@Z2)/L; ay=lt-G.T@E
  dx=(lt-op(f,B))/L
  Fm=cap(f);assert Fm<.75;om=J(span(hh))/(1-J(Fm))
  JJ=np.eye(2)-h
  q1=-a@JJ.T@U-D@JJ.T@G
  q2=.5*((L2-1)*al.T@al+be.T@be-2*th*al.T@be-op(ga,ga))
  q2+=op(u,dt-D@al-a@be)
  q2+=.5*p*op(f,f)-op(dp,f)+.5*L2*((1+q)*op(f,f)+4*op(f,a@al))
  q2-=op(f,w@bej+th*dt+N*hh)
  q2-=U.T@(al+op(a,f))+G.T@(be+Bp@alj-op(eb,ga))+H.T@(bej+op(D,f))+op(k,dp)
  q3=-op(u,al.T@be)+op(dp*.5-f*p/3,f,f)+L2*(op(f,al.T@al)+op(f,f,a@al))-op(f,U.T@al+H.T@bej)
  q4=-op(dp,f,f,f)/3+(p+dmax)*op(f,f,f,f)/(4*(1-J(Fm)))+.5*L2*op(f,f,al.T@al)
  both=both+op(c,c,c,q1)+op(o2,q2)+op(c,q3)+q4
  ou=[]
  for omega in [om[0],om[1]]:
   M=rows((ax+omega*dx).T,ay.T,k,c)
   ou.append(transform(newt(M),M)-op(o2,omega*f,dt-f*N))
  outs.append(ou)
 return [both+l+h for l,h in itertools.product(*outs)]
