"""Exact cyclic-clipping theorem numerically evaluated on V11 energy traces.
Model coefficients only, no device data. Includes exhaustive small integer tests.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import json, math, platform
import numpy as np
from reproduce_v11 import trace
P=Path(__file__).resolve().parent

def step(s,x,C):return min(C,max(0,s+x))
def cycle(s,x,C):
    spill=used=grid=0.; hist=[s]
    for z in x:
        if z>=0:
            n=min(C,s+z);spill+=s+z-n
        else:
            n=max(0,s+z);used+=s-n;grid+=-(s+z-n)
        s=n;hist.append(s)
    return dict(end=s,grid=grid,spill=spill,used=used,peak=max(hist),hist=hist)

def fixed(x,C):
    l=cycle(0.,x,C)['end'];u=cycle(C,x,C)['end'];D=sum(x)
    return l if D<=0 else u

def zero_spill_capacity(x):
    # negative total: max circular contiguous sum, including empty interval.
    # Two repetitions of Lindley recursion reach the minimal periodic trajectory.
    assert sum(x)<0
    s=0.;peak=0.
    for z in x:s=max(0.,s+z)
    for z in x:s=max(0.,s+z);peak=max(s,peak)
    return peak

def test():
    # integer arithmetic tests for clip composition and least cyclic grid use.
    # DP permits every integer charge/discharge choice, not just greedy.
    tests=0
    for n in (1,2,3,4):
      for x in product(range(-2,3),repeat=n):
       for C in range(4):
        fun=lambda s: __import__('functools').reduce(lambda z,v:step(z,v,C),x,s)
        l,u=fun(0),fun(C);D=sum(x)
        assert all(fun(s)==min(u,max(l,s+D)) for s in range(C+1))
        start=l if D<=0 else u;assert fun(start)==start
        gr=0;s=start
        for z in x:
            sn=step(s,z,C);gr+=max(0,sn-s-z) if z<0 else 0;s=sn
        best=math.inf
        for s0 in range(C+1):
            dp={s0:0}
            for z in x:
                dd={}
                for s,g in dp.items():
                    allowed=range(s,min(C,s+z)+1) if z>=0 else range(max(0,s+z),s+1)
                    for q in allowed:
                        cost=g+(q-s-z if z<0 else 0)
                        dd[q]=min(dd.get(q,math.inf),cost)
                dp=dd
            best=min(best,dp.get(s0,math.inf))
        assert gr==best,(x,C,gr,best)
        if D<0:
            cstar=max([0]+[sum((x+x)[i:i+j]) for i in range(n) for j in range(1,n+1)])
            # exact integer check, no float approximation
            s0=0
            for z in x:s0=max(0,s0+z)
            s=s0;peak=0
            for z in x:s=max(0,s+z);peak=max(peak,s)
            assert peak==cstar
        tests+=1
    return tests

def analyze(F,N,U):
    eta=.9;rho=.95;capture=.95;aux=.02*U;df=np.diff(F);x=np.where(df>=0,-df/eta,-df*rho).tolist();D=sum(x);assert D<0
    Cstar=zero_spill_capacity(x);rows=[];traces=[]
    for C in [0.,.1,.25,.5,1.,2.,3.,4.,8.,Cstar]:
        s=fixed(x,C);r=cycle(s,x,C);a=cycle(0.,x,C);assert abs(r['end']-s)<1e-10
        assert abs(r['grid']-(-D+r['spill']))<1e-10
        assert abs(r['grid']+r['used']-sum(-v for v in x if v<0))<1e-10
        traces.append(r.pop('hist'));a.pop('hist')
        rows.append(dict(capacity=C,start=s,**r,eta_cyclic=2*capture*N/(r['grid']+aux),eta_empty=2*capture*N/(a['grid']+aux)))
    return dict(pairs=N,matter_energy=U,net_storage_increment=D,zero_spill_capacity=Cstar,ideal_credit_efficiency=2*capture*N/(-D+aux),rows=rows),traces

def main():
    tests=test(); print('exact small integer cyclic checks',tests,flush=True)
    v=json.load(open(P/'control_v10.json'))['sampled_best']['wall_net']; rows=[]
    for steps in [8000,16000]:
        F,N,U=trace(v['b'],v['phase'],steps);r,tr=analyze(F,N,U);r['steps']=steps;rows.append(r)
        np.savetxt(P/f'cyclic_trace_v12_{steps}.csv',np.column_stack([np.linspace(0,20,len(F)),F,*tr]),delimiter=',',header='time,port_energy,'+','.join('storage_'+str(a['capacity']) for a in r['rows']),comments='')
    out=dict(exact_integer_tests=tests,b=v['b'],phase=v['phase'],eta_source=.9,return_fraction=.95,collection=.95,aux_fraction=.02,rows=rows,python=platform.python_version(),numpy=np.__version__)
    (P/'cyclic_buffer_v12.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));print('PASS')
if __name__=='__main__':main()
