"""Diagnostic quadrature for a finite sufficient set of scalar inequalities."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.special import roots_hermitenorm, ndtr, owens_t
import sys,csv,time
rho=.45;r=.36;kap=rho/(1+rho);tau=rho/(1-rho)
s,t,nu,lam,chi,eta=[.756895261374,.483124080848,.763047757503,.169783877924,.524135788969,-.034652729986]
k=rho*chi;q=s*s;mu=lam*t*t;zeta=chi-k;Y=1-lam-2*k*chi+k*k;V=1-lam
p=lam*(1+q-t*t)+k*(chi+2*eta);l=(lam+k*k)**.5
def F(x):return np.sqrt(2*np.pi)*np.exp(x*x/2)*ndtr(x)
def diag(x,b):
 v=x*np.sqrt((1+b)/(1-b))
 t=np.sqrt((1-b)/(1+b))
 return 2*np.pi*np.exp(x*x/(1-b))/np.sqrt((1-b)*(1+b))*np.maximum(0.,ndtr(v)-2*owens_t(v,t))
def fields(n):
 global A,B,X,D,Z,w
 y,W=roots_hermitenorm(n)
 c,z2=(a.flatten() for a in np.meshgrid(s*y,y))
 w=np.outer(W,W).flatten()/(2*np.pi)
 I=w>1.e-16
 c=c[I];z2=z2[I];w=w[I]
 h=-rho*eta/q*c+np.sqrt(mu-(rho*eta/s)**2)*z2;B=nu-c;A=(h-k*B)/l
 Z=np.sqrt(p)/l*F(A)+F(B);P=np.sqrt(p)/l*F(A)/Z
 X=P*(A+1/F(A))/l;D=(1-P)*(B+1/F(B))
def nodes():
 pos=[.02]
 while pos[-1]<2499.75:pos.append(pos[-1]*(1.11 if pos[-1]<2 else 1.27))
 neg=[.02]
 while neg[-1]<.654:neg.append(min(.654,neg[-1]*1.11))
 return np.r_[-np.array(neg)[::-1],-.015,-.01,-.005,0,.005,.01,.015,pos]
slopes=np.array([-.62,-.5,-.4,-.325,-.26,-.21,-.17,-.135,-.105,-.08,-.06,-.045,-.033,-.024,-.017,-.012,-.008,-.005,-.003,-.0015,0,.0015,.003,.005,.008,.012,.017,.024,.033,.045,.06,.08,.105,.135,.17,.21,.26,.325,.40])
class Node:
 def __init__(self,f,left,right):
  Q=self.Q=(1+np.sqrt(1+4*f*f))/2
  a=self.a=f/Q;self.f=f;self.z=Q-f
  self.mmax=1.2 if left<=0 else zeta*(1-self.u(left))+.746*np.sqrt(1-self.u(left)**2)
  def pad(x):
   z=min(abs(f),abs(x)); Z=max(abs(f),abs(x))
   h=(x-f)**2/8
   return np.array([2*h/(1+4*z*z)**1.5,h*min(2*Z,1.)**2/((1+np.sqrt(1+4*z*z))/2)**2])
  self.delta,self.eps=np.maximum(pad(left),pad(right))
  self.U=Q-self.delta
  S=1/np.sqrt(Q)
  R1=self.R1=np.sqrt(l*l+r*(Q-1));R2=self.R2=1/S
  x=self.x=(l*A-r*a/(1+a)*X)/R1
  y=self.y=(B-a/(1+a)*D)/R2
  P=self.P=np.sqrt(p)/R1/np.sqrt(S)/Z
  T=self.T=np.sqrt(S)/Z
  self.K=P*P*diag(x,r*f/R1**2)
  self.H=T*T*diag(y,a)
  self.w=w@(a/(1+a)*(r*X*X+D*D))
  self.err=(r+Y)*self.delta+.5*self.eps
 @staticmethod
 def u(f):return 2*f/(1+np.sqrt(1+4*f*f))
def profile(a,b):
 x,y=a.x,b.y
 z=slopes[:,None]
 s=np.sqrt(1-z*z)
 j=(x+z*y)/s;h=(y+z*x)/s
 C=.5*(ndtr(j)+ndtr(h))-owens_t(j,(h/j-z)/s)-owens_t(h,(j/h-z)/s)-.5*(j*h<0)
 J=2*np.pi*np.exp((x*j+y*h)/s/2)*np.maximum(0.,C)/s
 R=a.P*b.T
 L=F(x)*F(y)
 N=a.K+b.H+2*R*L
 val=(J-L)@(w*R/N)
 val[slopes==0]=0
 return w@np.log(N),a.R1*b.R2*slopes,val
def edges(pair):
 _,t,d=pair
 x=np.r_[0.,np.diff(d)/np.diff(t)]
 assert (np.diff(x)>0).all()
 return x,d-t*x,t,d
def arc(M,N,L,h,k):
 x,w,t,d=M; y,u,s,c=N
 b=L-k*x
 j=(b[:,None]<=(s+h*y)[None,:]).argmax(1)
 j[b>s[-1]+h*y[-1]]=len(y)
 v=np.maximum(j-1,0)
 V=np.maximum(y[v],(b-s[v])/h)
 V=np.minimum(V,np.r_[y,np.inf][j])
 return np.max(w+(L-.5*h*x)*x+c[v]+V*(b-s[v]-.5*h*V))
def evaluate(a,b):
 P=profile(a,b);Q=profile(b,a) if a!=b else P
 M,N=edges(P),edges(Q)
 A=a.U*b.U+a.f*b.f
 B=a.U*b.U-a.f*b.f
 L=k*a.z*b.z
 const=P[0]+Q[0]+a.w+b.w+2*tau*zeta*zeta-4*tau*zeta*zeta*(a.U-a.f)*(b.U-b.f)+a.err+b.err
 h=rho*rho*A/(1-rho*rho); c=h/rho
 v=max(B-A,0)
 def run(h):return 2*max(arc(M,N,L,h,c),arc(N,M,L,h,c))
 ans=const+min(run(h-kap*v) if h>kap*v else np.inf,run(h)+v*min(a.mmax,b.mmax)**2/4)
 return ans/(a.a*a.a+b.a*b.a)
if __name__=='__main__':
 fields(int(sys.argv[1])); g=nodes();print(len(g),g[[0,-1]],len(w))
 T=[Node(x,g[max(0,i-1)],g[min(len(g)-1,i+1)]) for i,x in enumerate(g)]
 start=time.monotonic();E=[]
 for i,a in enumerate(T):
  for j,b in enumerate(T[:i+1]):
   if max(abs(a.f),abs(b.f))<.0199:continue
   G=evaluate(a,b);E.append((G,i,j,a.a,b.a))
 print('n,finite,time',len(E),np.isfinite(E).all(),time.monotonic()-start)
 for item in sorted(E,reverse=True)[:15]:print(*(float(z) for z in item))
 np.savetxt('nodes'+sys.argv[1]+'.csv',np.array(E),delimiter=',',header='score,i,j,overlap_a,overlap_b')
