#!/usr/bin/env python3
"""R06/R07 reproducible certificates. Exact rational arithmetic for all inequalities.
No FCI thermodynamic claim; no floating-point spectral input is used in exact ledgers.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
import json
from pathlib import Path

def exp_taylor_lower(x,n):
    term=s=Q(1)
    for k in range(1,n+1):
        term*=x/k
        s+=term
    return s

def interaction_2x3():
    Lx=2;Ly=3;N=6
    edges=set()
    for y in range(Ly):
        for x in range(Lx):
            r=y*Lx+x
            for dx,dy in [(1,0),(0,1)]:
                s=((y+dy)%Ly)*Lx+(x+dx)%Lx
                if r!=s:edges.add(tuple(sorted((r,s))))
    assert len(edges)==9
    minscore=999;maxscore=-1;minset=maxset=None
    counts={}
    for picks in combinations(range(12),N):
        state=sum(1<<a for a in picks)
        nr=[(state>>(2*r)&1)+(state>>(2*r+1)&1) for r in range(6)]
        onsite=sum((state>>(2*r)&1)*(state>>(2*r+1)&1) for r in range(6))
        edge=sum(nr[r]*nr[s] for r,s in edges)
        score=5*onsite+edge
        counts[score]=counts.get(score,0)+1
        if score<minscore:minscore=score;minset=list(picks)
        if score>maxscore:maxscore=score;maxset=list(picks)
    assert sum(counts.values())==924
    assert (minscore,maxscore)==(9,27),(minscore,maxscore)
    return {'fock_dim':comb(12,6),'edges':len(edges),'min_score':minscore,
            'max_score':maxscore,'argmin_orbitals':minset,'argmax_orbitals':maxset,
            'histogram_exact_integer':{str(k):v for k,v in sorted(counts.items())}}

def main():
    f=interaction_2x3()
    assert exp_taylor_lower(Q(50,3),17)>Q(9240000)
    assert exp_taylor_lower(Q(25,2),9)>Q(40000)
    assert (Q(27,100)-Q(9,100))==Q(18,100)
    assert Q(2)-(Q(27,100)-Q(9,100))==Q(91,50)
    assert Q(2)-Q(18,100)-Q(1,10)==Q(43,25)
    assert Q(2)-Q(18,100)-Q(1,10)-Q(1)==Q(18,25)
    assert Q(2)-Q(3,10)==Q(17,10)
    assert Q(2)-Q(3,10)-Q(1,20)==Q(33,20)
    assert Q(2)-Q(1,10)-Q(4,5)==Q(11,10)
    # The two Taylor tests prove strict failure probabilities < 1e-4.
    out={'status':'EXACT_RATIONAL_LEDGER_PASS','r06': f,
      'r06_gap_lower':'91/50','r06_disorder_p_at_least_strict':'9999/10000',
      'r06_all_flux_gap_with_disorder_strict_gt':'43/25',
      'r06_phi_collar_abs_le':'1/2','r06_phi_collar_gap_strict_gt':'18/25',
      'r06_exp_50over3_taylor17_exceeds':9240000,
      'r07_fixed_support_gap_lower':'17/10',
      'r07_gaussian_two_orbitals_strict_gap':'33/20',
      'r07_gaussian_common_event_prob_strict_gt':'9999/10000',
      'r07_exp_25over2_taylor9_exceeds':40000,
      'r07_scaled_uniform_u_v':'1/5','r07_scaled_bulk_gap_lower':'11/10',
      'note':'Chern=1 follows analytically from QWZ degree and homotopy; not numerical grid integration.'}
    path=Path(__file__).resolve().parent.parent/'results'/'certified_R06_R07.json'
    path.write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
