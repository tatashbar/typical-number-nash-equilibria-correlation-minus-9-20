"""Select small diagnostic lists of active slopes. No validity claims."""
from atlas import *
import atlas
def arg(M,N,L,h,k):
 x,w,t,d=M; y,u,s,c=N
 b=L-k*x
 j=(b[:,None]<=(s+h*y)[None,:]).argmax(1)
 j[b>s[-1]+h*y[-1]]=len(y)
 v=np.maximum(j-1,0)
 V=np.maximum(y[v],(b-s[v])/h);V=np.minimum(V,np.r_[y,np.inf][j])
 z=w+(L-.5*h*x)*x+c[v]+V*(b-s[v]-.5*h*V)
 i=np.argmax(z)
 return z[i],x[i],V[i]
def row(a,b):
 P=profile(a,b);Q=profile(b,a) if a!=b else P
 A=a.U*b.U+a.f*b.f;B=a.U*b.U-a.f*b.f
 L=k*a.z*b.z
 const=P[0]+Q[0]+a.w+b.w+2*tau*zeta*zeta-4*tau*zeta*zeta*(a.U-a.f)*(b.U-b.f)+a.err+b.err
 h=rho*rho*A/(1-rho*rho); c=h/rho;v=max(B-A,0)
 R=a.a*a.a+b.a*b.a
 def pick(h,add):
  if h<=0:return (999,1,2,3)
  p=[20];q=[20]
  for i in range(81):
   M=edges((0,P[1][p],P[2][p]));N=edges((0,Q[1][q],Q[2][q]))
   g,x,y=arg(M,N,L,h,c);k,Y,X=arg(N,M,L,h,c)
   if k>g:g,x,y=k,X,Y
   J=(const+2*g+add)/R
   if J<-.007:return (len(p)+len(q),J,p,q)
   n,m=np.argmax(x*P[1]-P[2]),np.argmax(y*Q[1]-Q[2])
   if n in p and m in q:return (999,J,p,q)
   p=sorted(set(p+[int(n)]));q=sorted(set(q+[int(m)]))
  raise AssertionError
 choices=[pick(h-kap*v,0)] if v==0 else [pick(h-kap*v,0),pick(h,v*min(a.mmax,b.mmax)**2/4)]
 idx=np.argmin([r[0] for r in choices]);n,z,p,q=choices[idx]
 return n,z,idx,','.join(map(str,p)),','.join(map(str,q))
if __name__=='__main__':
 fields(int(sys.argv[1]));g=nodes()
 T=[Node(x,g[max(0,i-1)],g[min(len(g)-1,i+1)]) for i,x in enumerate(g)]
 from collections import Counter
 C=Counter()
 with open('sparse'+sys.argv[1]+'.tsv','w') as F:
  print('i','j','count','score','choice','slope_i','slope_j',sep='\t',file=F)
  for i,a in enumerate(T):
   for j,b in enumerate(T[:i+1]):
    if max(abs(a.f),abs(b.f))<.0199:continue
    z=row(a,b);C[z[0]]+=1;print(i,j,*z,sep='\t',file=F)
 print(C)
