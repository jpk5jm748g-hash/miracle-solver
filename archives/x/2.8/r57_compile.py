#!/usr/bin/env python3
"""R57 exact-rational deterministic Loewner-monotone local effect compiler.

Given R56-compatible JSON with an explicit rational convex mixture and a
mathematically certified positive full-state margin delta, output M identically
weighted NONZERO local positive contractions whose average K_M satisfies
K-C_F >= delta I ==> K_M-C_F >= (delta-R/M)I and
V^*KV <= U_F ==> V^*K_M V <= U_F.

The general QMA to feasible mixture interface is NOT solved. In particular the
program does NOT check input PSD inequalities or positive-contraction claims.
"""
from fractions import Fraction as Q
from pathlib import Path
import argparse, json
from r56_compile import parse, ez

def nz(mat):
    return any(x[0]!=0 or x[1]!=0 for row in mat for x in row)

def compile_effects(spec, expanded=False):
    N,delta,grouped=parse(spec)
    keys=sorted(grouped)
    h=len(keys)
    if h==0: raise ValueError('empty positive mixture')
    M=1 if h==1 else (Q(16*(h-1))/delta).__ceil__()
    w=[grouped[S]['weight'] for S in keys]
    q=[(M*wi).__floor__() for wi in w]
    R=M-sum(q)
    assert 0<=R<=h-1
    loss=Q(R,M)
    assert loss<=delta/16
    active=[i for i,(S,qa) in enumerate(zip(keys,q)) if qa>0 and nz(grouped[S]['matrix'])]
    if not active:
        raise ValueError('no nonzero retained effect; positive-margin input certificate is not satisfied')
    pivot=max(active,key=lambda i:(q[i],-i))
    # All former zero slots, including floor copies of zero matrices, are
    # reassigned to the pivot support.  Scaling the pivot's effect exactly
    # preserves the total numerator operator.
    T=sum(q[i] for i in active)
    extra=M-T
    assert extra>=R
    entries=[]
    for i in active:
        S=keys[i];a=grouped[S];count=q[i]
        if i==pivot: count+=extra
        scale=Q(q[i],count)/a['weight']
        mat=[[ez((scale*z[0],scale*z[1])) for z in row] for row in a['matrix']]
        entries.append({'support':list(S),'multiplicity':count,'matrix':mat})
    assert sum(e['multiplicity'] for e in entries)==M
    res={'version':'R57','N':N,'delta':str(delta),'original_group_count':h,
         'M':M,'floor_counts':q,'fractional_remainder_integer':R,
         'exact_loewner_loss_bound':str(loss),
         'certified_full_state_soundness_margin':str(delta-loss),
         'universal_margin_floor':str(Q(15,16)*delta),
         'all_output_effects_nonzero':True,
         'input_certificate':'ASSUMED (not verified by compiler)',
         'global_Gaussian_filter_QMA_compilation':'NOT_CLOSED',
         'effects':entries}
    if expanded:
        res['expanded_effects']=[{'support': e['support'],'matrix':e['matrix']}
                                 for e in entries for _ in range(e['multiplicity'])]
    return res

def main():
    p=argparse.ArgumentParser()
    p.add_argument('input');p.add_argument('output');p.add_argument('--expanded',action='store_true')
    a=p.parse_args()
    result=compile_effects(json.loads(Path(a.input).read_text()),a.expanded)
    Path(a.output).write_text(json.dumps(result,indent=2)+'\n')
    print(f"R57: M={result['M']}; h={result['original_group_count']}; "
          f"R={result['fractional_remainder_integer']}; "
          f"certified_margin={result['certified_full_state_soundness_margin']}; "
          f"nonzero_effects={sum(e['multiplicity'] for e in result['effects'])}")
if __name__=='__main__':main()
