"""Records check. Full proof arithmetic is run by replay.sh."""
from pathlib import Path
from itertools import product,combinations_with_replacement
from fractions import Fraction as Q
import re

base=Path(__file__).resolve().parent.parent
def require(ok):
    if not ok: raise ValueError('incorrect record')

for name,n,d in [('table.txt',58,4),('sixth.txt',6,6)]:
    lines=(base/'code/moments'/name).read_text().splitlines()
    indices=product(range(n),combinations_with_replacement(range(5),d))
    for line,(idx,mon) in zip(lines,indices,strict=True):
        j,*ii,l,r=line.split()
        require(int(j)==idx and tuple(map(int,ii))==mon and Q(l)<=Q(r))
    print('PASS',name,len(lines),'labeled intervals')
root=(base/'code/moments/cert.log').read_text().splitlines()
for i,c in enumerate('.75689526137 .48312408085 .76304775750 .16978387792 .52413578897 -.03465272999'.split()):
    a,b=map(Q,re.search(r'\[(.*), (.*)\]',root[i]).groups())
    require(Q(c)-Q('9e-11') < a < b < Q(c)+Q('9e-11'))
print('PASS refined root fits inside the six working enclosures')
rows=(base/'results/ledger.txt').read_text().splitlines()
bounds=list(zip([210,122,80,55,38,24,14,6],['414','395','208','194','169','71','17','5.17'],
                 ['2.97','5.44','4.61','4.66','7.55','5.69','3.51','3.02']))
worst=None
for line,(cell,k,s) in zip(rows,product(range(128),range(4),[-1,1]),strict=True):
    i,j,t,x,y,z=line.split()
    require((int(i),int(j),int(t))==(cell,k,s))
    m,e,f=map(Q,(x,y,z))
    hi,lo,r=bounds[cell//16]
    require(abs(m-e-f)<Q('1e-17'))
    require(0<e*10**6<hi and f*10**6>Q(lo) and m>e*Q(r))
    item=(m-e,cell,k,s)
    if worst is None or item<worst:worst=item
require(worst[1:]==(127,0,1) and worst[0]>Q('5.17e-6'))
print('PASS 1024 ledger rows, all bounds in the certificate index and minimum location')

# The set of retained vertices and every allowance are verified without
# using the numerical optimizer or rerunning the Gaussian integrations.
import csv
from decimal import Decimal as D,getcontext
from hashlib import sha256
import sys
getcontext().prec=64
sys.path.insert(0,str(base/'code/lower'))
from maximize import grid
_,pairs,ordered=grid()
root=base/'results/lower'
def read(file,sep=','):
    with file.open(newline='') as f:
        yield from csv.DictReader(f,delimiter=sep)
def key(r):return int(r['i']),int(r['j'])
wanted={}
for r,ij in zip(read(base/'code/lower/grid/sparse24.tsv','\t'),pairs,strict=True):
    require(key(r)==ij)
    i,j=ij
    a,b=(set(map(int,r[n].split(','))) for n in ('slope_i','slope_j'))
    require(20 in a and 20 in b and a|b<=set(range(39)))
    wanted[i,j]=a if i>j else a|b
    if i>j:wanted[j,i]=b
received={}
for r in read(root/'integrals.csv'):
    ij=key(r)
    require(ij not in received and ij in ordered and D(r['D20'])==0)
    available={i:D(r[f'D{i}']) for i in range(39) if r[f'D{i}']}
    require(available.keys()==wanted[ij])
    received[ij]=D(r['L']),max(available.values())
require(ordered==received.keys() and len(ordered)==13875)
worst=None
for v,b,ij in zip(read(root/'vertices.csv'),read(root/'budget.csv'),pairs,strict=True):
    require(key(v)==key(b)==ij)
    require(v['status']=='PASS' and v['Wupper']==b['Wupper'])
    require(v['margin_after_tail']==b['margin_after_tail'])
    for label,k in (('ij',ij),('ji',ij[::-1])):
        require((D(b[f'L{label}_up']),D(b[f'max_D{label}_up']))==received[k])
    charges=('mesh_reserve_per_integral','exterior_L_per_integral','exterior_D_per_integral',
             'W_common_reserve_bound','outside_square')
    require(tuple(D(b[t]) for t in charges)==tuple(map(D,('1e-9','1.26e-10','2.362e-9','1.57e-8','1e-10'))))
    w=D(v['Wupper'])
    require(D(v['margin_after_tail'])==-w-D('1e-10')>0)
    if worst is None or w>worst[0]:worst=w,ij
require(len(pairs)==6993 and worst==(D('-0.000003150697563066121453'),(42,39)))
print('PASS 13875 integral records, 6993 complete budgets, worst upper',worst[0],'at',worst[1])
for var,lo,hi in [('At stationary root S','.1981269210','.1981269238'),('p','.33469910','.33469922')]:
    line=next(r for r in (root/'value.log').read_text().splitlines() if r.startswith(var+' ['))
    x,y=map(D,line.split('[')[1].strip(']').split(','))
    require(D(lo)<x<=y<D(hi))
print('PASS stationary value and activity records')
anchor=(base/'code/local/r2_anchor.txt').read_bytes()
require(sha256(anchor).hexdigest()=='84ef29b97b9ab8b4ac0f87b69a55eca73f6dca2b873bbbb886350e10f1dcfd50')
for file in ('ball/r2_anchor.txt','path/r2_anchor.txt','dual/r2_anchor.txt','moments/anchor.txt'):
    require((base/'code'/file).read_bytes()==anchor)
require(anchor.splitlines()[:7]==(base/'code/lower/anchor.txt').read_bytes().splitlines())
print('PASS common stationary input')
if '--companion' in sys.argv:
    # Optional folder after --companion: a checkout of the public package of "Payoff Correlation and the
    # Typical Number of Nash Equilibria" (version 1.2); default: that repository beside this one.
    k=sys.argv.index('--companion')
    folder=Path(sys.argv[k+1]) if k+1<len(sys.argv) else base.parent/'payoff-correlation-typical-number-nash-equilibria'
    data=(folder/'results/dual/dual_intervals.txt').read_bytes()
    require(data.startswith(anchor))
    print('PASS exact match to the covariance and root table of the payoff-correlation package')
for file,marker in [('results/barrier.log','1024 independent confirmations'),
                    ('code/local/run.log','leaves 1121123'),('code/local/transfer.log','PASS 4096 corners'),
                    ('results/dual.log','PASS enhanced projected comparison'),
                    ('results/finite.log','PASS leaves 671158')]:
    require(marker in (base/file).read_text())
print('PASS upper comparison records')
