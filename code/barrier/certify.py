"""Check the entire tube by 128 x 4 x 2 rigorous tests. Optional witness generator."""
from pathlib import Path
import sys
import numpy as np
import concurrent.futures as cf
import argparse
import os
from tube import mat, J, sy
import verify
from independent import confirm
base=Path(__file__).resolve().parent
y=np.load(base/'knots.npy',allow_pickle=False)
assert y.shape==(33,2,15,13) and y.dtype==np.float64 and np.isfinite(y).all()
assert np.array_equal(y[:,1,14],y[:,1,5])
def cell(i,stored):
    j=i//4
    h=J(((i%4)*2+1)/8,1/8)
    ce=(1-h)*y[j]+h*y[j+1]
    corners=mat((j+h)/32,ce)
    result=[]
    checks=[]
    for k,Q in enumerate(corners):
        assert np.min(Q.r)>=0
        err=4.00000001*np.linalg.norm(sy(Q.r+2.e-13*(abs(Q.a)+abs(Q.b))+1.e-250))+1.e-100
        for sign in (-1,1):
            q=Q.a+sign*Q.b
            if stored is None:
                t=(i+(sign+1)*.5)/128
                rad=.106*(1-t)**1.5+.004*t
                for goal,steps in [(.09,80),(.26,180),(.55,500)]:
                    w=verify.find(q,target=goal*rad**2,iters=steps,scale=.45)
                    a,B,m=verify.trial(q,w)
                    trial=(a,B.astype(np.float32),m)
                    if verify.check_int(q,trial)>1.25*err:break
                result.append(trial)
            else:
                trial=stored[len(checks)]
            margin=verify.check_int(q,trial)
            confirm(q,trial,err)
            assert np.isfinite(margin) and np.isfinite(err)
            checks.append([i,k,sign,margin,err,margin-err])
    return checks,result

def run():
    if not __debug__:raise ValueError('Do not suppress assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--generate',type=Path)
    ap.add_argument('--jobs',type=int,default=4)
    ap.add_argument('--input',type=Path,default=base/'proof.npz')
    ap.add_argument('--detail',type=Path)
    args=ap.parse_args()
    if args.generate: records=[None]*128
    else:
        with np.load(args.input,allow_pickle=False) as z:
            a,B,m=z['a'],z['B'],z['m']
        assert a.shape==(1024,) and B.shape==(1024,91,91) and m.shape==(1024,91)
        trip=list(zip(a,B,m))
        records=[trip[i:i+8] for i in range(0,1024,8)]
    allchecks=[];out=[]
    with cf.ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for i,(checks,certs) in enumerate(pool.map(cell,range(128),records)):
            allchecks.extend(checks);out.extend(certs)
            if any(c[-1]<5.e-6 for c in checks):print('tight',min(checks,key=lambda c:c[-1]),flush=True)
    log=np.array(allchecks)
    if args.detail:np.savetxt(args.detail,log,fmt=['%d','%d','%d']+['%.16e']*3)
    assert len(log)==1024 and np.all(np.isfinite(log))
    print('minimum difference %.8g, minimum ratio %.8g' % (log[:,5].min(),(log[:,3]/log[:,4]).min()))
    print('worst',log[log[:,5].argmin()])
    assert np.all(log[:,5]>5.1e-6)
    if args.generate:
        a,B,m=zip(*out)
        np.savez_compressed(args.generate,a=np.array(a),B=np.array(B),m=np.array(m))
    print('PASS 128 closed cells, 4 corners, 2 endpoints, 1024 integer checks, 1024 independent confirmations.')
if __name__=='__main__':run()
