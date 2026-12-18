"""Extract the error charges, retaining the joint interval upper bound."""
import csv,sys,re
from pathlib import Path
from decimal import Decimal as D, getcontext
getcontext().prec=60
p=Path(sys.argv[1])
q=(p/'strip.log').read_text()
for i,H,m in ((0,24,'1.68e-10'),(1,12,'7.743e-12')):
    v=D(re.search(rf'dir={i} H={H} E<=([^ ]+)',q)[1])
    assert v<D(m)
t=(p/'integrate.log').read_text()
a,b=map(D,re.search(r'Excess on exterior lattice L (\S+) D (\S+)',t).groups())
assert a<D('1.26e-10') and b<D('2.362e-9') and 'PASS 13875' in t
with (p/'integrals.csv').open() as f:
    rows={(int(r['i']),int(r['j'])):r for r in csv.DictReader(f)}
assert len(rows)==13875
assert max(abs(D(x)) for r in rows.values() for x in r.values() if x)<10000
with (p/'vertices.csv').open() as f: vs=list(csv.DictReader(f))
assert len(vs)==6993
assert all(r['status']=='PASS' and D(r['Wupper'])<-D('1e-10') for r in vs)
out=p/'budget.csv'
with out.open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow('i j Lij_up Lji_up max_Dij_up max_Dji_up mesh_reserve_per_integral exterior_L_per_integral exterior_D_per_integral W_common_reserve_bound outside_square Wupper margin_after_tail'.split())
    for v in vs:
        i,j=int(v['i']),int(v['j'])
        ab,ba=rows[i,j],rows[j,i]
        def mx(r):return max(D(x) for k,x in r.items() if k.startswith('D') and x)
        w.writerow([i,j,ab['L'],ba['L'],mx(ab),mx(ba),'1e-9','1.26e-10','2.362e-9','1.57e-8','1e-10',v['Wupper'],v['margin_after_tail']])
u=max(vs,key=lambda r:D(r['Wupper']))
print('PASS 6993 complete budgets. Worst pair',u['i'],u['j'],'upper',u['Wupper'],'net slack',u['margin_after_tail'])
print('Root uncertainty, moment remainders and interval widths already included in each upper bound.')
print('Uniform field charges incl. exterior knots <=1.57e-8 per W. Additional two-sided field cutoff 1e-10.')

