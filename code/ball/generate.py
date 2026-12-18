"""Build an enclosing ellipsoid for the coefficients. Every accepted factor
is checked by rational Schur complements, independently of its origin."""
import sys,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certify import *
q,plus,minus=setup(Path(__file__).with_name("r2_anchor.txt"))
f=open(sys.argv[1],"w",encoding="ascii")
for sg,T in [(1,plus),(-1,minus)]:
 G=matrix(lambda x:-q(x,sg,True)[0],6)
 V=matrix(lambda x:q(x,sg,True)[1],6)
 h=pivots(matrix(lambda x:-q(x,sg)+Q(35,1000)*q(x,sg,True)[0],6))
 print('mode',sg,'0.965 slack pivot >',int(1e6*h),'millionths')
 L=[[0.]*6 for _ in range(6)]
 for i in range(6):
  for j in range(i+1):
   x=float(G[i][j].mid())-sum(L[i][k]*L[j][k] for k in range(j))
   L[i][j]=math.sqrt(x) if i==j else x/L[j][j]
 R=[[0.]*6 for _ in range(6)]
 for j in range(6):
  for i in reversed(range(j+1)):
   R[i][j]=((i==j)-sum(L[k][i]*R[k][j] for k in range(i+1,j+1)))/L[i][i]
 C=[[Q(round(1.003*x*1e7),10**7) for x in row] for row in R]
 cols=list(zip(*C))
 h=pivots([[sandwich(G,u,v)-int(i==j) for j,v in enumerate(cols)] for i,u in enumerate(cols)])
 print('verified enclosing factor, pivot >',int(1e6*h),'millionths')
 for u in cols:
  for x in list(u)+mul(Q(1,1000),mv(T,u)):
   check((10**10*x).denominator==1 and abs(10**10*x)<2**52)
   print(int(10**10*x),file=f)
# independent bound for the mixed quadratic error
(s,t,nu,lam,chi,eta),R=anchor(Path(__file__).with_name("r2_anchor.txt"))
r=Q(-9,20); mu=lam*t*t; w=eta/s
# Z11=c/s, Z12=(r*w2)/(mu-r^2*w^2)*(h-r*w*c/s)+residual
a=r*(mu-w*w).sqrt()/(mu-r*r*w*w)
v=mul(a,[-r*w/s,1]+[0]*10)
B=R[0][0]/(s*s)+sandwich(R,v)+1-a*a*(mu-r*r*w*w)
print('second moment Z1*d',B)

check(B.h*10<22*S)
