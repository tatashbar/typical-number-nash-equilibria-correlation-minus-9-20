"""Optional numerical design of the fixed 33 knots. Only the final arrays
are used in the proof. The seed is a fitted affine trial at zero. The quadratic
tensor is a pilot Hessian, with no certified accuracy assumed."""
import numpy as np
import scipy.linalg as la
import sys
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'local'))
import metric
from common import anchor
H2=np.load(base/'quadratic.npy',allow_pickle=False)
ctrl=np.load(base/'seed.npy',allow_pickle=False)
c=np.eye(13)[0]
(s,t,nu,lam,chi,eta)=[float(x.mid()) for x in anchor(base.parent/'local'/'r2_anchor.txt')[0]]
r=-.45;R=np.sqrt(1-r*r);mu=lam*t*t;q=s*s;th=r*chi;L2=lam+th*th;L=np.sqrt(L2)
p=lam*(1+q-t*t)-th*(chi+2*eta);z=(1+r)*chi
a=np.array([s,0]);w=np.array([eta/s,np.sqrt(mu-eta*eta/q)]);D=w+th*a
em=(z+(1+r)*(chi*q+eta))/nu
Zm=chi*a+r*w;Zpsi=-lam*a+th*w
P=np.array([[1/s,0],[-w[0]/s/w[1],1/w[1]]])
B1=P@np.array([Zm,Zpsi]);ebar=P@np.array([em,0])
A0=np.array([[1/s,0],[-w[0]/s/w[1],1/w[1]]])
C1=R*A0@np.stack([w,chi*w])
RB=np.eye(2)-np.outer(ebar,ebar)-B1@B1.T-C1@C1.T
rv,vs0=la.eigh(RB)
N=nu*em-Zm@a
def ET(t):
 W=(vs0/np.sqrt(1-(1-t*t)*rv))@vs0.T
 h=W@(np.eye(2)-(1-t)*RB)
 return W,h
e0=np.eye(7);o,x,y,mes,ps,z3,z4=e0
a0=w[0]*R/np.sqrt(mu-r*r*w[0]**2);b0=w[1]/np.sqrt(mu-r*r*w[0]**2)
Z1=np.array([x,r*(b0*y-a0*z3)+R*z4]);Z2=np.array([r*x+R*(a0*y+b0*z3),b0*y-a0*z3])
B=nu*o-s*x
lin=np.outer(ebar,o)+B1@Z1+C1@(Z2-r*Z1)/R
ef=A0@np.stack([s*mes,.2*ps])
def op(*xs):
 t=1.
 for x in xs:t=np.multiply.outer(t,x)
 return t
def mode(t,sg,scale=0.0,price=1.):
 W,h=ET(t); E=W@((1-t)*lin+t*ef)
 Bp=W@B1; eb=W@ebar
 I=np.eye(15 if sg==1 else 14);al=I[:2];be=I[2:4];ga=I[4];dp=I[5] if sg>0 else 0*I[5]
 U=I[6:8];G=I[8:10];H=I[10:12];k=I[12];f=I[13];u=I[14] if sg>0 else I[5]
 Dlt=op(ga,o)-sg*al.T@Z1
 ax=(th*Dlt+op(u-th*f,B)+U.T@E+H.T@Z2)/L; ay=Dlt-G.T@E
 C=np.vstack([ax.T,ay.T,k,k*0])
 V=C.T@H2@C
 def dot2(x,y):return op(x,y)+op(y,x)
 sym=lambda x:x+x.T
 bas=(L2-1)*al.T@al+be.T@be-th*sym(al.T@be)-op(ga,ga)+op(dp,dp)/(2*p)-op(u,u)*(1+sg/r)
 bas+=dot2(u,em*ga-sg*Zm@al-D@al-a@be)-sym(U.T@al+G.T@(be+sg*Bp@al-op(eb,ga))+sg*H.T@be+op(k,dp))
 bas+=dot2(f,-dp+2*L2*a@al-u*N-th*(em*ga-sg*Zm@al)-a@U-D@H-sg*w@be)
 bas+=2*op(f,f)*(.5*p+.5*L2*(1+q)+th*N)
 J=np.eye(2)-h
 bias= -2*(a@J.T@U+D@J.T@G) if sg>0 else 0*ga
 M=-bas-price*V-scale*op(f,f)
 T=-la.solve(M[6:,6:],M[6:,:6])
 trans=np.vstack([np.eye(6),T])
 center=la.solve(M,bias)/2
 return trans,center,trans.T@(-bas-V)@trans,trans.T@(-bas)@trans
def cnst(t,rad,price=1.,mult=1.):
 J=[]
 for i,sg in enumerate((1,-1)):
  T,ce,M,G=mode(t,sg,price=price,scale=mult)
  if i:T=np.vstack([T,T[5]]);ce=np.r_[ce,ce[5]]
  main=mode(t,sg)
  S=main[2]
  ce=main[1] if not i else 0*ce
  if t==0:
   S=np.array(metric.Mplus if not i else metric.Mminus)*1e-6
   if not i:ce=ce+T@(np.array(metric.center)*1e-6-ce[:6])
  W=T@la.inv(la.cholesky(S))*rad
  J.append(op(ce,c)+W@np.eye(13)[1+i*6:7+i*6])
 return np.array(J)

def proposed(t):
 radius=.106*(1-t)**1.5+.004*t
 zero=cnst(1e-12,.106,1.18,.25)
 return cnst(max(1e-12,t),radius,1.18,.25)+(ctrl-zero)*(1-t)**3
if __name__=='__main__':
 data=np.array([proposed(i/32) for i in range(33)])
 data[0]=ctrl
 data[0,:,:,1:]*=1.00002
 data[-1,:,:,0]=0
 data[:,1,14]=data[:,1,5]
 ref=np.load(base/'knots.npy',allow_pickle=False)
 print('Maximum deviation from the certified knot table',abs(data-ref).max())
 print('Exact reproduction',np.array_equal(data,ref))
 if len(sys.argv)>1: np.save(sys.argv[1],data)
