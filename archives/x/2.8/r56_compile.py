#!/usr/bin/env python3
"""Exact-rational deterministic equal-weight local-effect compiler, QPCP R56.

Input JSON: {'N':int, 'delta':'p/q', 'effects':[{
  'weight':'p/q', 'support':[int,...],
  'matrix':[[['re','im'], ...], ...]
}...]}
Supports sorted ascending; a local matrix has size 2**len(support).

The input's R54 coupled soundness/completeness is a mathematical *certificate
premise* and is NOT verified by this program. Local effect positivity is
also a premise. This compiler produces exact rational output from these
premises. It makes NO QMA-hardness claim.
"""
from fractions import Fraction as Q
from pathlib import Path
import argparse, json

def cv(z):
    if isinstance(z,(list,tuple)):
        if len(z)!=2: raise ValueError('Matrix element must be [real,imag]')
        return (Q(z[0]),Q(z[1]))
    return (Q(z),Q(0))

def ez(z): return [str(z[0]),str(z[1])]

def count_dim(s): return 2**len(s)

def parse(spec):
    N=int(spec['N']); delta=Q(spec['delta'])
    if N<1 or not Q(0)<delta<=Q(1,16): raise ValueError('need N>=1, 0<delta<=1/16')
    effects=spec['effects']; weights_sum=Q(0); grouped={}
    for eff in effects:
        w=Q(eff['weight']); S=tuple(eff['support'])
        if w<0: raise ValueError('negative weight')
        if len(S)>N or S!=tuple(sorted(set(S))) or any(j<0 or j>=N for j in S):
            raise ValueError('invalid support')
        d=count_dim(S)
        mat=[[cv(z) for z in row] for row in eff['matrix']]
        if len(mat)!=d or any(len(row)!=d for row in mat): raise ValueError('local matrix dimension mismatch')
        weights_sum+=w
        if w==0: continue
        if S not in grouped:
            grouped[S]={'weight':Q(0),'matrix':[[[Q(0),Q(0)] for _ in range(d)] for _ in range(d)]}
        g=grouped[S]; g['weight']+=w
        for i in range(d):
            for j in range(d):
                z=mat[i][j];g['matrix'][i][j][0]+=w*z[0];g['matrix'][i][j][1]+=w*z[1]
    if weights_sum!=1: raise ValueError('weights must sum exactly to one')
    return N,delta,grouped

def compile_effects(spec,expanded=False):
    N,delta,grouped=parse(spec)
    keys=sorted(grouped)
    h=len(keys)
    M=(Q(16*h,1)/delta).__ceil__()
    w=[grouped[S]['weight'] for S in keys]
    floors=[(M*wi).__floor__() for wi in w]
    frac=[M*wi-f for wi,f in zip(w,floors)]
    remaining=M-sum(floors)
    order=sorted(range(h),key=lambda i:(-frac[i],i))
    for i in order[:remaining]:floors[i]+=1
    assert sum(floors)==M
    rho=sum((abs(Q(count,M)-wi) for count,wi in zip(floors,w)),Q(0))
    assert rho<=Q(h,M)<=delta/16
    eta=Q(32,5)*rho
    assert Q(0)<=eta<=Q(1,40)
    margin=delta-Q(37,5)*rho
    assert margin>=Q(43,80)*delta
    result={'version':'R56','N':N,'delta':str(delta),'M':M,'unique_supports':h,
            'rational_operator_error_bound':str(rho),
            'damping_factor_eta':str(eta),
            'guaranteed_full_state_soundness_margin':str(margin),
            'saturated_completeness_preserved':'if source coupled certificate holds',
            'premise':'input local effects positive contractions and coupled R54 certificate',
            'effects':[]}
    for S,c in zip(keys,floors):
        if c==0:continue
        g=grouped[S]
        factor=(1-eta)/g['weight']
        mat=[[ez((factor*z[0],factor*z[1])) for z in row] for row in g['matrix']]
        result['effects'].append({'support':list(S),'multiplicity':c,'matrix':mat})
    if expanded:
        result['expanded_effects']=[{'support':e['support'],'matrix':e['matrix']}
                                    for e in result['effects'] for _ in range(e['multiplicity'])]
        assert len(result['expanded_effects'])==M
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source_json')
    p.add_argument('-o','--out',required=True)
    p.add_argument('--expand',action='store_true')
    a=p.parse_args()
    res=compile_effects(json.loads(Path(a.source_json).read_text()),a.expand)
    Path(a.out).write_text(json.dumps(res,indent=2,ensure_ascii=False))
    print('R56 exact deterministic output: M=%s, supports=%s, margin=%s'
          %(res['M'],res['unique_supports'],res['guaranteed_full_state_soundness_margin']))

if __name__=='__main__':main()
