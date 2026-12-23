#!/usr/bin/env python3
"""R58 conditional finite-precision deterministic local-test compiler.

Input schema: {N, delta, weight_l1_error_bound, matrix_norm_error_bound,
  effects:[{weight_rational, support, matrix}]}.
The given error upper bounds and R54 all-state certificate are PREMISES,
not established by this script. The script checks rational syntax and
Hermiticity and builds exact-rational PSD-contraction formulas; correctness
of those formulas relies on supplied norm-error bounds.
"""
import argparse, json
from pathlib import Path
from fractions import Fraction as Q
from r56_compile import cv, ez

def frac_ceil(x): return -(-x.numerator//x.denominator)

def add_scaled(dst,src,scale):
    d=len(dst)
    for i in range(d):
        for j in range(d):
            dst[i][j][0]+=scale*src[i][j][0]
            dst[i][j][1]+=scale*src[i][j][1]

def scale_mat(mat,z):
    return [[[v[0]*z,v[1]*z] for v in row] for row in mat]

def convert(spec,expanded=False):
    N=int(spec['N']); delta=Q(spec['delta'])
    ew=Q(spec['weight_l1_error_bound']); eta=Q(spec['matrix_norm_error_bound'])
    if N<=0 or delta<=0 or delta>Q(1,16) or ew<0 or eta<0:
        raise ValueError('N>=1, 0<delta<=1/16, approximation bounds nonnegative')
    if ew>delta/128 or eta>delta/256:
        raise ValueError('precision contract must obey ew<=delta/128, eta<=delta/256')
    raw=[]
    for E in spec['effects']:
        w=Q(E['weight_rational']); S=tuple(E['support'])
        if w<0 or tuple(sorted(set(S)))!=S or len(S)>N or any(i<0 or i>=N for i in S):
            raise ValueError('bad weight/support')
        d=1<<len(S)
        A=[[cv(z) for z in row] for row in E['matrix']]
        if len(A)!=d or any(len(row)!=d for row in A): raise ValueError('bad matrix size')
        for i in range(d):
            for j in range(d):
                if A[i][j]!=(A[j][i][0],-A[j][i][1]):raise ValueError('matrix must be Hermitian')
        if w==0: continue
        raw.append((w,S,A))
    W=sum((x[0] for x in raw),Q(0))
    if W<=0: raise ValueError('zero total raw weight')
    # Explicit rational PSD repair of each approximate local effect.
    groups={}
    for w,S,A in raw:
        p=w/W; d=len(A)
        B=[[[ (A[i][j][0]+(eta if i==j else Q(0)))/(1+2*eta),
               A[i][j][1]/(1+2*eta)] for j in range(d)] for i in range(d)]
        if S not in groups:
            groups[S]={'w':Q(0), 'numerator':[[[Q(0),Q(0)] for j in range(d)] for i in range(d)]}
        groups[S]['w']+=p
        add_scaled(groups[S]['numerator'],B,p)
    supports=sorted(groups); h=len(supports)
    M=frac_ceil(Q(4*max(h-1,1),1)/delta)
    q=[(M*groups[S]['w']).numerator//(M*groups[S]['w']).denominator for S in supports]
    R=M-sum(q)
    assert 0<=R<=h-1 and Q(R,M)<=delta/4
    e=ew+2*eta/(1+2*eta)
    alpha=e/(Q(5,32)+e)
    margin=delta-e-Q(R,M)-alpha
    if not margin>=Q(203,320)*delta:raise AssertionError('internal precision ledger')
    # q_a copies of each grouped D_a / p_a, and R zero slots.
    # Replace all zero slots by splitting any surviving nonzero group.
    active=[]
    for i,S in enumerate(supports):
        if q[i]>0 and any(x[0]!=0 or x[1]!=0 for row in groups[S]['numerator'] for x in row):
            active.append(i)
    if not active: raise ValueError('no retained nonzero effect: certified-source premise inconsistent')
    T=sum(q[i] for i in active)
    pivot=max(active,key=lambda i:q[i])
    out=[]
    for i in active:
        S=supports[i]; c=q[i]+(M-T if i==pivot else 0)
        factor=(1-alpha)*Q(q[i],c)/groups[S]['w']
        mat=scale_mat(groups[S]['numerator'],factor)
        out.append({'support':list(S),'multiplicity':c,
                    'matrix':[[ez(z) for z in row] for row in mat]})
    assert sum(o['multiplicity'] for o in out)==M
    ans={'version':'R58','N':N,'delta':str(delta),
         'weight_l1_error_contract':str(ew),'matrix_norm_error_contract':str(eta),
         'rationalization_error_bound':str(e),'completeness_damping':str(alpha),
         'support_count_h':h,'M':M,'floor_counts':q,'zero_slot_count_R':R,
         'certified_soundness_margin':str(margin),
         'universal_margin_floor':str(Q(203,320)*delta),
         'all_output_effects_nonzero':True,
         'certificate_status':'CONDITIONAL on correct input accuracy and QG-3/QG-4 premise',
         'uniform_general_QMA_computation':'NOT_CLOSED','effects':out}
    if expanded:
        ans['expanded_effects']=[{'support':o['support'],'matrix':o['matrix']} for o in out for _ in range(o['multiplicity'])]
    return ans

def main():
    p=argparse.ArgumentParser()
    p.add_argument('input');p.add_argument('output');p.add_argument('--expanded',action='store_true')
    a=p.parse_args()
    ans=convert(json.loads(Path(a.input).read_text()),a.expanded)
    Path(a.output).write_text(json.dumps(ans,indent=2)+'\n')
    print('R58 M',ans['M'],'h',ans['support_count_h'],'margin',ans['certified_soundness_margin'])
if __name__=='__main__':main()
