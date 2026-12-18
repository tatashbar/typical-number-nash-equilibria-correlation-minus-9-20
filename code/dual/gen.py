from common import *
from matrices import plus,minus,oldplus,oldminus
q,cov= setup(Path('r2_anchor.txt'))
import math
f=open(sys.argv[1],"w",encoding="ascii")
def compare(M,N):
 return pivots([[M[i][j]-N[i][j] for j in range(6)] for i in range(6)])
def outer(a):return [[x*y for y in a] for x in a]
def diag(t):return [[t*x for x in row] for row in eye(6)]
def scale(M,t):return [[t*x for x in row] for row in M]
ep=[]
for sg,T in [(1,plus),(-1,minus)]:
 ext=lambda x: list(x)+mul(Q(1,10000),mv(T,x))
 G=matrix(lambda x:-q(ext(x),sg,True)[0],6)
 V=matrix(lambda x:q(ext(x),sg,True)[1],6)
 print('mode',sg,'variance pivot',float(compare(scale(G,Q(86,100)),V)))
 compare(scale(G,Q(35**2,100**2) if sg==1 else Q(57**2,100**2)),outer(eye(6)[5]))
 compare(G,diag(Q(1,2)));compare(diag(Q(40)),G)
 T0=oldplus if sg==1 else oldminus
 ext0=lambda x:list(x)+mul(Q(1,1000),mv(T0,x))+[0,0]
 G0=matrix(lambda x:-q(ext0(x),sg,True)[0],6)
 compare(G,scale(G0,Q(79,100))); compare(scale(G0,Q(145,100)),G)
 print('mode',sg,'metric ratio strictly between 0.79 and 1.45')
 caps=[100,85,165,117,74,119,247,20,23] if sg==1 else [109,85,166,127,73,134,191,24]
 for row,c in zip(T,caps):
  compare(scale(G,Q(c*c,10000)),outer(mul(Q(1,10000),row)))
 L=[[0.]*6 for _ in range(6)]
 for i in range(6):
  for j in range(i+1):
   x=float(G[i][j].mid())-sum(L[i][k]*L[j][k] for k in range(j))
   L[i][j]=math.sqrt(x) if i==j else x/L[j][j]
 R=[[0.]*6 for _ in range(6)]
 for j in range(6):
  for i in reversed(range(j+1)):
   R[i][j]=((i==j)-sum(L[k][i]*R[k][j] for k in range(i+1,j+1)))/L[i][i]
 C=[[Q(round(1.001*x*1e7),10**7) for x in row] for row in R]
 cols=list(zip(*C))

 h=pivots([[sandwich(G,u,v)-int(i==j) for j,v in enumerate(cols)] for i,u in enumerate(cols)])
 print('verified enclosing factor, pivot >',int(1e6*h),'millionths')
 for u in cols:
  ep.append(ext(u)+([u[5]] if sg<0 else []))
  for x in ep[-1]:
   check((10**11*x).denominator==1 and abs(10**11*x)<2**52)
   print(int(10**11*x),file=f)
f.close()
if len(sys.argv)<3:sys.exit(0)
rad=Q(sys.argv[3])
R=eye(12)
with open(sys.argv[2]) as f:
 for i in range(12):
  for j in range(i,12):
   lo,hi=map(float.fromhex,next(f).split())
   R[i][j]=R[j][i]=I(lo,hi)
# each side has the same interval enclosure and opposite signs in odd columns.
def rows(M,i):return sum(t.rad() for t in M[i])
def sign(i):return 1 if i<6 else -1

cache={}
for z in (1,-1):
 u=Q(63,100)*rad*z
 A=[q(x,sign(i),2,u) for i,x in enumerate(ep)]
 cache[z]=[[cov(a,b) for b in A] for a in A]
def form(i,j,sg,sg2):
 return (cache[sg][i][j]+sign(i)*sign(j)*cache[sg2][i][j])/2
for zz in (1,-1):
 for ww in (1,-1):
  V0=[[form(i,j,zz,ww)for j in range(12)]for i in range(12)]
  H=[]
  for i,x in enumerate(ep):
   line=[]
   for j,y in enumerate(ep):
    al=dot(x[:2],y[:2]); ab=dot(x[2:4],y[:2])+dot(x[:2],y[2:4])
    cost=(1+sign(i)*sign(j))*Q(32,100)*al-Q(63,100)*(zz+sign(i)*sign(j)*ww)*ab/2
    if i<6 and j<6:cost+=Q(1,1)*x[5]*y[5]
    t0=R[i][j].mid() if sign(i)==sign(j) else 0
    T=I(int(i==j)*Q(99,100))-V0[i][j]*(1+3*rad)-rad*(cost+(t0+int(i==j)*rows(R,i))/3)
    line.append(T)
   H.append(line)
  print('corners',zz,ww,'gap 0.01, remaining rational pivot',float(pivots(H)))
