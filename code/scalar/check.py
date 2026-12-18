#!/usr/bin/env python3
"""Exact interval check of the two supporting lines for active entropy.
All inequalities use rational bounds before decimals are printed.
"""
from fractions import Fraction as F
from math import factorial,isqrt

def dec(v):return F(str(v))
def down(x):return F(x*unit//1,unit)
def up(x):return -down(-x)
unit=10**30
class I:
 def __init__(self,a,b=None):
  if isinstance(a,I): self.lo,self.hi=a.lo,a.hi
  else: self.lo,self.hi=down(F(a)),up(F(a if b is None else b))
  assert self.lo<=self.hi
 def __neg__(self):return I(-self.hi,-self.lo)
 def __add__(self,b):
  b=I(b)
  return I(self.lo+b.lo,self.hi+b.hi)
 __radd__=__add__
 def __sub__(self,b):return self+(-I(b))
 def __rsub__(self,b):return -self+b
 def __mul__(self,b):
  b=I(b); z=[x*y for x in [self.lo,self.hi] for y in [b.lo,b.hi]]
  return I(min(z),max(z))
 __rmul__=__mul__
 def __truediv__(self,b):
  b=I(b)
  assert b.lo>0
  return self*I(1/b.hi,1/b.lo)
 def __rtruediv__(self,b):return I(b)/self
 def __lt__(self,b):return self.hi<I(b).lo
 def __gt__(self,b):return self.lo>I(b).hi
 def __repr__(self):return '[%.11f, %.11f]'%(float(self.lo),float(self.hi))
def sqrt(x):
 x=I(x)
 return I(F(isqrt(x.lo*unit**2//1),unit),F(isqrt(x.hi*unit**2//1)+1,unit))
def atan(k):
 s=sum(F((-1)**i,k**(2*i+1)*(2*i+1)) for i in range(24))
 return I(s,s+F(1,49*k**49))
pi=16*atan(5)-4*atan(239)
rem=I('-1e-24','1e-24')
def exp(x):
 x=I(x)
 assert -2<x<2 and F(9*2**40,factorial(40))<rem.hi
 s=I(1)
 for j in range(39,0,-1):s=1+x*s/j
 return s+rem
def log(x):
 x=I(x); z=(x-1)/(x+1)
 assert I('-.65')<z<I('.65') and 4*F('.65')**151<rem.hi
 s=I(0)
 for j in range(149,0,-2):s=1/I(j)+s*z*z
 return 2*z*s+rem
def J(u):
 # J = exp(u^2/2) [sqrt(pi/2) + integral_0^u exp(-x^2/2) dx]
 u=I(u)
 assert -2<u<2
 v=u*u/2; t=I(0)
 for j in range(39,-1,-1):
  t=I(F(1,factorial(j)*(2*j+1)))-v*t
 return exp(v)*(sqrt(pi/2)+u*t+rem)
def raw(d,l):
 y=sqrt(l); j=J(d/y)
 a=(d/y+1/j)/y
 return log(j/y)+(I(l)-1)/2,a,(1+d*a)/l
A=F('.787827901336');t=F('.576362147012');d0=-F(9,11)*A*t*t
l0=I('.831304522351','.831304522355')
assert raw(d0,l0.lo)[2]>1 and raw(d0,l0.hi)[2]<1
assert -F('1e-10')<raw(d0,l0)[1]-A<F('1e-10')
C0=raw(d0,l0)[0]
def loss(a,d,l):
 return C0-raw(d,l)[0]+(d-d0)*a-F(3,4)*(a-A)**2
for t,l,ends in [('-0.944','0.296147148535',['0','.744']),('.69','1.569582',['.827','1'])]:
 for a in ends:
  val=loss(F(a),F(t),F(l))
  assert F('.01600')<val
  print(t,l,a,val)
