"""Rational checks. No external packages or input files needed."""
from fractions import Fraction as F
from math import isqrt
def sqrtlo(v):
 n=10**30
 return F(isqrt(int(v*n*n)),n)
pos=[F(1,50)]
while pos[-1]<F('2499.75'):pos.append(pos[-1]*(F('1.11') if pos[-1]<2 else F('1.27')))
neg=[F('.02')]
while neg[-1]<F('.654'):neg.append(min(F('.654'),neg[-1]*F('1.11')))
mesh=[-t for t in neg[::-1]]+[F(i,200) for i in range(-3,4)]+pos
def f(a):return F(a)/(1-F(a)**2)
assert mesh[0]<f('-.494') and mesh[-1]>f('.9998') and f('.02')>F('.02')
count=sum(max(abs(x),abs(y))>=F('.02') for j,x in enumerate(mesh) for y in mesh[:j+1])
assert len(mesh)==118 and count==6993
r=F('.36')
for j,x in enumerate(mesh):
 q=(1+sqrtlo(1+4*x*x))/2
 for y in mesh[max(j-1,0):j+2]:
  t=1+4*min(x*x,y*y)
  err=(y-x)**2/(4*t*sqrtlo(t))
  assert q-err > abs(x)
 assert F('.474777')**2+r*(q-1)>r*abs(x)
 assert abs(x)<3000 and q <2999
 assert (F('.474780')**2+r*(q+F(1,10**25)-1))*3000<3000**2
assert 10**7*102*F(10,27)**50<F('1e-10')
print('PASS coverage, U > |f|, diagonal precisions, scale and tail arithmetic')
print('nodes',len(mesh),'pairs',count)
