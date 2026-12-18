"""Exact rational verification of the finite piecewise-quadratic maximum.

Input CSV: i,j,L,D0,...,D38, one row per ordered pair. Each number L,Dk is
an UPPER bound including all integration errors over the stationary root box. A blank Dk
omits that slope. D20 must be 0. This program checks the finite implication
only; it cannot certify the input integrals by itself.

Usage: python3 -I maximize.py integrals.csv vertices.csv
Optional --allow-open returns success even with vertices not passing the test.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import argparse
import csv

if not __debug__:
    raise RuntimeError("Run without optimization: assertions are part of the replay.")
HERE = Path(__file__).resolve().parent
ANCHOR_SHA = '3be1ad86d92ae425a940acd79f59079bdb91b1939f2b6a960d8ddd4abc2a057b'
DIGITS = 24
UNIT = 10**DIGITS
LIMIT = UNIT//10**10
RHO = F(9,20)
C = F(9,25)
TAU = RHO/(1-RHO)
KAPPA = RHO/(1+RHO)
SLOPES = tuple(map(F, (
    '-.62 -.5 -.4 -.325 -.26 -.21 -.17 -.135 -.105 -.08 -.06 -.045 -.033 '
    '-.024 -.017 -.012 -.008 -.005 -.003 -.0015 0 .0015 .003 .005 .008 .012 '
    '.017 .024 .033 .045 .06 .08 .105 .135 .17 .21 .26 .325 .40'
).split()))
assert len(SLOPES)==39 and SLOPES[20]==0 and sorted(set(SLOPES))==list(SLOPES)
assert all(abs(t)<1 for t in SLOPES)

def dyadic(token):
    """Parse an exact hexadecimal number without any floating-point conversion."""
    sign = -1 if token.startswith('-') else 1
    significand, exponent = token.lstrip('-').split('p')
    integer, fractional = significand.split('.')
    return sign * int(integer+fractional,16) * F(2)**(int(exponent)-4*len(fractional))

def root_box():
    data=(HERE/'anchor.txt').read_bytes()
    assert sha256(data).hexdigest()==ANCHOR_SHA
    rows=data.decode('ascii').splitlines()
    assert rows[0]=='anchor -9 20' and len(rows)==7
    bounds=[]
    for row in rows[1:]:
        name,x,y=row.split()
        assert name=='bbox'
        lo,hi=dyadic(x),dyadic(y)
        assert lo<=hi
        bounds.append((lo,hi))
    return bounds

_,_,_,(LAM_MIN,LAM_MAX),(CHI_MIN,CHI_MAX),_=root_box()
assert 0<LAM_MIN<LAM_MAX and 0<CHI_MIN<CHI_MAX
L2_MIN=LAM_MIN+(RHO*CHI_MIN)**2
L2_MAX=LAM_MAX+(RHO*CHI_MAX)**2
ZETA_MIN=(1-RHO)*CHI_MIN
ZETA_MAX=(1-RHO)*CHI_MAX
VY_MAX=1-LAM_MIN-RHO*(2-RHO)*CHI_MIN**2
assert 1-LAM_MAX-RHO*(2-RHO)*CHI_MAX**2>0
assert F('.474777')**2<L2_MIN<=L2_MAX<F('.474780')**2
assert 1-LAM_MIN-CHI_MIN**2<F('.746')**2
# For predecessor <= 0 the uniform bound is zeta + hypot(zeta,.746).
assert ZETA_MAX<F('1.2') and ZETA_MAX**2+F('.746')**2<(F('1.2')-ZETA_MAX)**2

def down(x):
    """Greatest integer <= UNIT*x; return the integer, not x."""
    return x.numerator*UNIT//x.denominator

def up(x):
    return -down(-x)

def fmt(k):
    """Print an integer in fixed-point units as an exact decimal."""
    if k is None:
        return ''
    assert isinstance(k,int)
    a,b=divmod(abs(k),UNIT)
    return ('-' if k<0 else '')+str(a)+'.'+str(b).zfill(DIGITS)

def radical(x):
    """Rational brackets on a real nonnegative square root."""
    a=isqrt(x.numerator*UNIT**2//x.denominator)
    lo,hi=F(a,UNIT),F(a+1,UNIT)
    assert lo*lo<=x<hi*hi
    return lo,hi

def grid():
    # The mesh is reconstructed as two geometric sequences and a central lattice.
    small=F(1,50)
    geometric=[small*F(111,100)**k for k in range(64)]
    neg=[-x for x in geometric if x<F(327,500)]
    assert len(neg)<64
    first=next(x for x in geometric if x>=2)
    large=[first*F(127,100)**k for k in range(64)]
    last=next(i for i,z in enumerate(large) if z>=F(9999,4))
    f=sorted([-F(327,500),*neg,*(F(n,200) for n in range(-3,4)),
              *(x for x in geometric if x<2),*large[:last+1]])
    assert len(f)==118 and len(set(f))==118
    tr=lambda a:a/(1-a*a)
    assert f[0] < tr(F('-.494')) and f[-1] > tr(F('.9998'))
    assert tr(small)>small and -small in f and small in f
    # Every interval potentially containing |u|>=.02 has *both* endpoints
    # outside the deleted central seven nodes (equality at +/- .02 is included).
    for x,y in zip(f,f[1:]):
        if y>=tr(small) or x<=-tr(small):
            assert min(abs(x),abs(y))>=small
    ordered={(i,j) for i,x in enumerate(f) for j,y in enumerate(f)
             if max(abs(x),abs(y))>=small}
    pairs=sorted((i,j) for i,j in ordered if i>=j)
    assert len(ordered)==13875 and len(pairs)==6993
    assert ordered==set(pairs)|{(j,i) for i,j in pairs}
    return f,pairs,ordered

def Q(x):
    a,b=radical(1+4*x*x)
    return (1+a)/2,(1+b)/2

def pads(x,y):
    l=min(abs(x),abs(y))
    h=max(abs(x),abs(y))
    t=1+4*l*l
    r=(x-y)**2/8
    return (2*r/(t*radical(t)[0]), r*min(2*h,1)**2/Q(l)[0]**2)

class Node:
    def __init__(self,x,left,right):
        self.x=x
        self.qlo,self.qhi=Q(x)
        d,e=map(max,zip(pads(x,left),pads(x,right)))
        self.d=F(up(d),UNIT)
        self.e=F(up(e),UNIT)
        self.u=self.qlo-self.d             # lower value of U_f, not a strategy
        self.z=self.qhi-x                 # upper value of Z_f
        self.r2lo=L2_MIN+C*(self.qlo-1)
        self.r2hi=L2_MAX+C*(self.qhi-1)
        assert self.u>abs(x) and self.r2lo>C*abs(x)
        assert self.qhi<3000 and abs(x)<3000
        assert self.r2hi*3000<3000**2
        if left<=0:
            self.M=F('1.2')
        else:
            a=left/Q(left)[1]            # u(left) lower bound, positive
            self.M=ZETA_MAX*(1-a)+F('.746')*radical(1-a*a)[1]
        self.M=F(up(self.M),UNIT)

def hull(lines):
    """For x>=0, represent max(s*x-d) by (left endpoint,s,d) records.
    Lines are in increasing slope order. No convexity of input costs assumed.
    Integer s,d are measured in UNITs; endpoints remain exact fractions."""
    pieces=[]
    for s,d in lines:
        while pieces:
            left,p,q=pieces[-1]
            assert s>p
            t=F(d-q,s-p)
            if t>left:
                break
            pieces.pop()
        pieces.append((t if pieces else F(0),s,d))
    return pieces

def arc(left,right,B,H,J):
    """Fix x at each left-envelope break and maximize in y exactly.
    At the first segment the maximizer may be y=0. At a jump the
    derivative may change sign without a zero in either open segment."""
    ans=None
    for x,s,d in left:
        a=B-J*x
        # Binary search for the last nonnegative right derivative.
        lo,hi=0,len(right)
        while lo<hi:
            m=(lo+hi)//2
            t,v,_=right[m]
            if a-v>=H*t:
                lo=m+1
            else:
                hi=m
        if lo==0:
            y=F(0)
            w=right[0][2]
        else:
            _,v,e=right[lo-1]
            y=(a-v)/H
            if lo<len(right):
                y=min(y,right[lo][0])
            w=e-v*y
        w+=d-s*x+B*x+a*y-H*(x*x+y*y)/2
        if ans is None or w>ans:
            ans=w
    return ans

def max2(left,right,B,H,J):
    assert J>H>0 and B>=0
    return 2*max(arc(left,right,B,H,J),arc(right,left,B,H,J))

def supports(a,b,costs):
    rslo=radical(a.r2lo*b.qlo)[0]
    rshi=radical(a.r2hi*b.qhi)[1]
    assert 0<rslo<=rshi<3000
    lines=[(down(t*(rslo if t>=0 else rshi)),costs[m])
           for m,t in enumerate(SLOPES) if m in costs]
    assert (0,0) in lines
    return hull(lines)

def compute(a,b,ab,ba):
    # All rational coefficients are rounded outward just once before maximizing.
    prod=a.x*b.x
    Alow=a.u*b.u+prod
    assert Alow>0
    skew=max(F(0),-2*prod)
    h=RHO**2*Alow/(1-RHO**2)
    H=down(h)
    J=down(h/RHO)
    Hred=down(h-KAPPA*skew)
    B=up(RHO*CHI_MAX*a.z*b.z)
    skewcost=up(skew*min(a.M,b.M)**2/4)
    pad=up((VY_MAX+C)*(a.d+b.d)+(a.e+b.e)/2)
    sign=up(2*TAU*ZETA_MAX**2-4*TAU*ZETA_MIN**2*(a.u-a.x)*(b.u-b.x))
    ell,cd=ab
    ell2,dc=ba
    constant=pad+sign+ell+ell2
    left=supports(a,b,cd)
    right=supports(b,a,dc)
    base=max2(left,right,B,H,J)
    plus=skewcost-((-base.numerator)//base.denominator)
    if Hred>0:
        reduced=max2(left,right,B,Hred,J) if Hred!=H else base
        red=-((-reduced.numerator)//reduced.denominator)
    else:
        red=None
    T=min(plus,red) if red is not None else plus
    W=constant+T
    return (W,-LIMIT-W,pad,sign,constant,B,H,J,Hred,skewcost,red,plus,T,
            len(cd),len(dc),len(left),len(right))

def read_data(path,ordered):
    data={}
    with open(path,newline='') as f:
        rows=csv.reader(f)
        assert next(rows)==['i','j','L']+['D'+str(m) for m in range(39)]
        for row in rows:
            assert len(row)==42
            ij=tuple(map(int,row[:2]))
            assert ij in ordered and ij not in data,ij
            ell=up(F(row[2]))
            d={m:up(F(v)) for m,v in enumerate(row[3:]) if v.strip()}
            assert d[20]==0
            data[ij]=ell,d
    assert ordered==data.keys(),(len(ordered-data.keys()),'missing')
    return data

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input')
    parser.add_argument('output')
    parser.add_argument('--allow-open',action='store_true')
    args=parser.parse_args()
    mesh,pairs,ordered=grid()
    nodes=[Node(x,mesh[max(0,i-1)],mesh[min(i+1,len(mesh)-1)]) for i,x in enumerate(mesh)]
    print('PASS rational geometry:',len(nodes),'nodes,',len(ordered),'directions,',len(pairs),'unordered pairs')
    data=read_data(args.input,ordered)
    print('Input SHA256',sha256(Path(args.input).read_bytes()).hexdigest())
    print('Nonzero standard slopes supplied:',sum(len(v)-1 for _,v in data.values()))
    worst=None
    unresolved=0
    with open(args.output,'w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow('i j Wupper margin_after_tail padding_up shift_up constant_up b_up h_lo j_lo Hred_lo skewcost_up reduced_up additive_up Tstar_up slopes_i slopes_j arcs_i arcs_j status'.split())
        for i,j in pairs:
            result=compute(nodes[i],nodes[j],data[i,j],data[j,i])
            w=result[0]
            if worst is None or w>worst[0]:
                worst=(w,i,j)
            passed=w< -LIMIT
            if not passed:
                unresolved+=1
                print('OPEN',i,j,fmt(w))
            writer.writerow([i,j,*map(fmt,result[:-4]),*result[-4:],'PASS' if passed else 'OPEN'])
    w,i,j=worst
    print('Worst W upper',fmt(w),'at',i,j)
    print('Smallest post-tail margin',fmt(-LIMIT-w))
    print('Passing',len(pairs)-unresolved,'open',unresolved)
    if unresolved and not args.allow_open:
        raise SystemExit(1)

if __name__=='__main__':
    main()
