"""Stress-test the final maximization without the stack or binary search.

Usage: python3 -I stress.py integrals.csv vertices.csv
Only the scalar step is tested, conditional on valid integral enclosures.
"""
import csv
from fractions import Fraction as F
import math
from pathlib import Path
import random
import sys
import re
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D))
import maximize as m
if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

def pieces(lines):
    # Solve all inequalities (a-c)*x >= b-d defining an active line directly.
    intervals=[]
    for a,b in lines:
        left=[F(0)]
        right=[]
        for c,d in lines:
            if c!=a:
                (left if c<a else right).append(F(b-d,a-c))
        l=max(left)
        if not right or l<=min(right):
            intervals.append((l,min(right) if right else None,a,b))
    assert intervals
    return intervals

def all_edges(L,R,B,H,J):
    assert 0<H<J
    best=None
    for X,Y in ((L,R),(R,L)):
        for x,_,a,b in X:
            p,q=x.numerator,x.denominator
            for lo,hi,c,d in Y:
                r,s=(B-c)*q-J*p,H*q
                if r*lo.denominator<lo.numerator*s:
                    r,s=lo.numerator,lo.denominator
                elif hi is not None and r*hi.denominator>hi.numerator*s:
                    r,s=hi.numerator,hi.denominator
                # Twice the objective, over the denominator (q*s)^2.
                u,v,w=p*s,r*q,q*s
                num=2*((B-a)*u*w+(B-c)*v*w+(b+d)*w*w-J*u*v)-H*(u*u+v*v)
                den=w*w
                if best is None or num*best[1]>best[0]*den:
                    best=(num,den)
    return F(*best)

def artificial():
    rng=random.Random(2502757)
    def stress_lines(i):
        slopes=sorted(rng.sample(range(-18,19),rng.randrange(1,17)))
        if i%4==0:
            d=[0]*len(slopes)
        elif i%4==1:
            d=[3*x for x in slopes]
        elif i%4==2:
            d=[x*x for x in slopes]
        else:
            d=[rng.randrange(-8,9) for _ in slopes]
        return list(zip(slopes,d))
    for i in range(256):
        A=stress_lines(i)
        E=stress_lines(i//4)
        B,H=rng.randint(0,40),rng.randint(1,30)
        J=H+rng.randint(1,25)
        got=m.max2(m.hull(A),m.hull(E),B,H,J)
        assert got==all_edges(pieces(A),pieces(E),B,H,J)
    print("PASS 256 exact synthetic maxima, including coincident breakpoints and nonconvex costs")

def units(x):
    y=F(x)*m.UNIT
    assert y.denominator==1
    return y.numerator

def roots(v):
    K=10**54
    s=math.isqrt(v.numerator*K*K//v.denominator)
    return F(s,K),F(s+1,K)

def check():
    # Verify the actual text of the standard slope array.
    src=(D/'grid'/'atlas.py').read_text()
    tokens=re.search(r'slopes=np.array\(\[([^]]*)\]',src)[1].split(',')
    slopes=tuple(F(x) for x in tokens)
    assert slopes==m.SLOPES
    vals,pairs,dirs=m.grid()
    nodes=[m.Node(x,vals[max(0,n-1)],vals[min(117,n+1)]) for n,x in enumerate(vals)]
    costs=m.read_data(sys.argv[1],dirs)
    for k,a in enumerate(nodes):
        x=vals[k]
        qlo,qhi=[(1+v)/2 for v in roots(1+4*x*x)]
        assert a.qlo<=qlo and qhi<=a.qhi
        for y in vals[max(0,k-1):k+2]:
            if y==x:
                continue
            l,h=sorted([abs(y),abs(x)])
            v=roots(1+4*l*l)[0]
            assert a.d>=(x-y)**2/(4*v**3)
            assert a.e>=(x-y)**2*min(2*h,1)**2/(2*(1+v)**2)
    def lines(i,j):
        a,b=nodes[i],nodes[j]
        # Reconstruct the 24-place slopes and check against finer enclosures.
        lo=m.radical(a.r2lo*b.qlo)[0]
        hi=m.radical(a.r2hi*b.qhi)[1]
        upper,lower=roots(a.r2hi*b.qhi)[1],roots(a.r2lo*b.qlo)[0]
        vals=[]
        for k,d in costs[i,j][1].items():
            t=slopes[k]
            z=(lo if t>=0 else hi)*t
            c=z.numerator*m.UNIT//z.denominator
            assert F(c,m.UNIT)<=t*(lower if t>=0 else upper)
            vals.append((c,d))
        return vals
    total=0
    checked=0
    records=set()
    with open(sys.argv[2]) as f:
        for row in csv.DictReader(f):
            i,j=int(row['i']),int(row['j'])
            assert i>=j and (i,j) in dirs and (i,j) not in records
            records.add((i,j))
            left,right=pieces(lines(i,j)),pieces(lines(j,i))
            a,b=nodes[i],nodes[j]
            h,jmix,B,Hred=map(lambda k:units(row[k]),('h_lo','j_lo','b_up','Hred_lo'))
            def ceil(x):
                return (x.numerator+x.denominator-1)//x.denominator
            U,V=a.qlo-a.d,b.qlo-b.d
            h0=(U*V+a.x*b.x)*m.RHO**2/(1-m.RHO**2)
            skew=max(-2*a.x*b.x,0)
            assert F(h,m.UNIT)<=h0 and F(jmix,m.UNIT)<=h0/m.RHO
            assert F(Hred,m.UNIT)<=h0-skew*m.KAPPA
            assert F(B,m.UNIT)>=m.RHO*m.CHI_MAX*a.z*b.z
            assert F(row['skewcost_up'])>=skew*min(a.M,b.M)**2/4
            assert F(row['padding_up'])>=(m.VY_MAX+m.C)*(a.d+b.d)+(a.e+b.e)/2
            assert F(row['shift_up'])>=2*m.TAU*(m.ZETA_MAX**2-2*m.ZETA_MIN**2*(U-a.x)*(V-b.x))
            const=units(row['padding_up'])+units(row['shift_up'])+costs[i,j][0]+costs[j,i][0]
            assert const==units(row['constant_up'])
            val=all_edges(left,right,B,h,jmix)
            total+=2*len(left)*len(right)
            base=ceil(val)+units(row['skewcost_up'])
            assert base==units(row['additive_up'])
            result=base
            if Hred>0:
                if Hred!=h:
                    val=all_edges(left,right,B,Hred,jmix)
                    total+=2*len(left)*len(right)
                reduced=ceil(val)
                assert reduced==units(row['reduced_up'])
                result=min(result,reduced)
            else:
                assert row['reduced_up']==''
            assert result==units(row['Tstar_up'])
            assert units(row['Wupper'])==result+const
            assert units(row['margin_after_tail'])==-m.LIMIT-result-const
            passed=result+const < -m.LIMIT
            assert row['status']==('PASS' if passed else 'OPEN')
            checked+=passed
    assert records==set(pairs)
    print('PASS exact edge search:',total,'edge cases over',len(records),'unordered maxima')
    print('Passing conditional on upper integrals:',checked,'open:',len(records)-checked)

if __name__=='__main__':
    artificial()
    check()
