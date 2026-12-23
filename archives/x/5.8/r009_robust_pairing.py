"""Exact head/tail certificates for convex hulls of printed Al spectral measures.
Floating-point solve proposes a strictly positive vector; all accepted tests use
integer/fraction arithmetic. No continuum or physical error claim.
"""
from pathlib import Path
from fractions import Fraction as F
import json, math, numpy as np
from r008_pairing_tail import build, tail_bounds, S
ROOT=Path(__file__).resolve().parent

def data():
    a=json.loads((ROOT/'r006_al_integrals.json').read_text())+json.loads((ROOT/'r006_material_audit.json').read_text())['Al']
    p=ROOT/'r009_refined_al.json'
    if p.exists(): a+=json.loads(p.read_text())
    return a

def calc(modes,T,N,saved=None):
    # (1-delta)B* - A_ph is an M-matrix candidate (all offdiagonals <=0).
    if saved is None:
        mid,err,Blo,Bhi,lo,hi,C=build(modes,T,N,F(0),True)
        b=np.array(Blo,dtype=float)/S
        H=mid.astype(float)/S
        eig=float(np.linalg.eigvalsh(H/np.sqrt(b[:,None]*b[None,:]))[0])
        if eig<=0: raise ValueError('No positive head margin in this comparison')
        delta=F(max(1,int(eig*4000)),10000)
    else: delta=F(saved['delta'])
    mid,err,Blo,Bhi,lo,hi,C=build(modes,T,N,delta,True)
    # prove exact sign of off-diagonal entries from nonnegative L's; use interval upper for cross.
    assert all(int(mid[i,j])+int(err[i,j])<=0 for i in range(N) for j in range(N) if i!=j)
    if saved is None:
        x=np.linalg.solve(mid.astype(float)/S,np.ones(N)); assert np.min(x)>0
        v=np.maximum(1,np.rint(x/max(x)*10**9)).astype(np.int64)
    else:v=np.asarray(saved['v'],dtype=np.int64)
    assert len(v)==N and np.min(v)>0
    # Object integers avoid overflow. This proves (H_mid-E)v>0.
    vo=v.astype(object)
    residual=(mid.astype(object)-err.astype(object))@vo
    margin=int(min(residual));assert margin>0
    tau,c=tail_bounds(Blo,hi,C,N); assert tau<1 and c<delta*(1-tau), (float(delta),float(tau),float(c))
    # Strict spectral gap for comparison (sufficient common margin).
    lower=F(0); upper=min(delta,1-tau)
    for _ in range(40):
        g=(lower+upper)/2
        if (delta-g)*(1-tau-g)>c: lower=g
        else:upper=g
    assert lower>0
    return dict(T0_K=str(T),N=N,delta=str(delta),v=[int(z) for z in v],integer_residual_min=str(margin),tau=str(tau),cross_squared=str(c),normalized_gap_lower=str(lower),normalized_gap_display=float(lower))

def main(verify=False):
    old=json.loads((ROOT/'r009_robust_pairing.json').read_text()) if verify else None
    oldmap={(r['artifact'],r['width_Ry']):r for r in old['certificates']} if old else {}
    out=[];fail=[]
    for a in data():
        T=F(4 if a['alat_bohr']==6.75 else 25)
        for r in a['rows'][:4]:
            meta=dict(alat_bohr=a['alat_bohr'],artifact=a['artifact'],q_mesh=a['q_mesh'],width_Ry=r['width_Ry'],lambda_printed=r['lambda'])
            try:
                prior=oldmap.get((a['artifact'],r['width_Ry']))
                if verify and prior is None: raise ValueError('No stored positive certificate')
                cert=calc(r['modes'],T,256,prior);cert.update(meta)
                if prior is not None: assert cert==prior
                out.append(cert);print('CERTIFIED',a['alat_bohr'],a['artifact'],r['width_Ry'],T,cert['normalized_gap_display'],flush=True)
            except (AssertionError,ValueError) as e:
                fail.append(dict(meta,reason=str(e)));print('NOT CERTIFIED',meta,str(e),flush=True)
    result=dict(scope='Convex hull of the explicitly certified printed spectral measures at each lattice separately; arbitrary nonnegative Coulomb strength; B* comparison valid for all T>=T0. Physical continuous-spectrum errors not certified.',certificates=out,failures=fail)
    if verify:
        assert len(out)==len(old['certificates']);assert set((r['artifact'],r['width_Ry']) for r in fail)==set((r['artifact'],r['width_Ry']) for r in old['failures'])
    else:(ROOT/'r009_robust_pairing.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print('SUMMARY',len(out),len(fail),flush=True)
if __name__=='__main__':
    import sys
    main('--verify' in sys.argv)
