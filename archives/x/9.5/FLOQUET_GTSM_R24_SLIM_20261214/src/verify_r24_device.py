"""R24 actual direct-routing per-period tests, local RWA full six-qutrit density.
Blueprint device/BLUEPRINT_R24.md specified before running. Not extracted chip.
"""
import verify_r23_pulse as w
from verify_r23 import np,la,old,ROOT,N,g,J,h,T,CAL
from functools import lru_cache
import json,sys,time,math
BASE=w.ch
origfusion=w.v.fusion

def configure(m,virtual,route='direct',xwidth=.015,zzwidth=.010):
    a=2*np.pi*CAL['alpha_MHz'];s=np.sqrt(m*m-CAL['adjacent_charge_ratios'][1]**2/2)
    w.DUR['SWAP']=np.pi*(1-m-s)/a;w.CHI=np.pi*(1-m+s)/w.DUR['SWAP'];w.DUR['X']=xwidth;w.DUR['ZZ']=zzwidth
    BASE.cache_clear();w.fit.cache_clear()
    @lru_cache(None)
    def ch(d,gate,phi,case,ss,kind='charge'):
        if gate=='Z' and virtual:
            U=np.diag(np.exp(1j*phi*np.arange(d)));return np.kron(U,U.conj()),np.zeros(d*d),0.
        return BASE(d,gate,phi,case,ss,kind)
    def fusion(periods,delta,defer=False):
        assert not defer
        steps=origfusion(1,delta,False)
        if route=='direct': steps=steps[:-3]+[('SWAP',tuple((i,i+N//2) for i in range(N//2)),np.pi/2)]
        return steps*periods
    w.v.gate_channel=ch;w.v.fusion=fusion
    return dict(m=m,virtual_Z=virtual,route=route,swap_ns=1000*w.DUR['SWAP'],exchange_MHz=1/(4*w.DUR['SWAP']),chi_MHz=w.CHI/(2*np.pi),x_ns=xwidth*1000,zz_ns=zzwidth*1000)

def run(cfg,case,p=20,d=3,delta=.2):
    r=w.v.run(d,p,delta,case,False);r.update(cfg);r['pass_model']=bool(r['overlap']>=.9 and r['max_layer_leakage']<=.01 and r['energy_error']<=.1);return r

def main():
    p=list(range(N))
    for k in range(3):
        for i in range(k%2,N,2):j=(i+1)%N;p[i],p[j]=p[j],p[i]
    q=list(range(N))
    for i in range(N//2):q[i],q[i+N//2]=q[i+N//2],q[i]
    assert p==q
    path=ROOT/'results/r24_device.json';out={'scope':'pre-extraction ideal disjoint RWA channels; actual three simultaneous antipodal physical swaps per period; no deferred routing','route_permutation':q,'runs':[]}
    for m,virtual in [(2,True),(3,True),(4,True),(6,True),(2,False),(3,False)]:
        cfg=configure(m,virtual)
        for case in ['nominal','stress']:
            out['runs'].append(run(cfg,case));path.write_text(json.dumps(out,indent=2));print('R24',out['runs'][-1],flush=True)
if __name__=='__main__':main()
