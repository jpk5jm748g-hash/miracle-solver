#!/usr/bin/env python3
"""Exhaustive exact two-distinct-location Pauli error pairs for R06.
The ensemble assumes conditional uniform nonidentity Pauli for each faulty
location. No physical source is assigned this model by fiat.
"""
import json
from collections import defaultdict
from fractions import Fraction
from math import comb
from pathlib import Path
import certify_r06 as C
ROOT=Path(__file__).resolve().parent.parent

def main():
    R=C.analyze(True); byloc=defaultdict(list)
    for f in R['faults']:byloc[(f.check,f.loc_index)].append(f)
    decode={k:next(iter(v)) for k,v in R['keys'].items()}
    good=wrong=reject=0
    good_co=wrong_co=reject_co=Fraction(0)
    bytype={}
    locations=list(sorted(byloc))
    for i,li in enumerate(locations):
        ai=byloc[li]
        for lj in locations[i+1:]:
            bj=byloc[lj]
            nbad=nreject=ngood=0
            for f in ai:
                sigA=C.complete_signature(f)
                for h in bj:
                    sigB=C.complete_signature(h)
                    key=tuple(x^y for x,y in zip(sigA,sigB))
                    e=C.mul(f.data,h.data)
                    if key not in decode: nreject+=1
                    elif C.coset(e)!=decode[key]:nbad+=1
                    else:ngood+=1
            assert nbad+nreject+ngood==len(ai)*len(bj)
            wrong+=nbad;reject+=nreject;good+=ngood
            wrong_co+=Fraction(nbad,len(ai)*len(bj))
            reject_co+=Fraction(nreject,len(ai)*len(bj))
            good_co+=Fraction(ngood,len(ai)*len(bj))
    assert wrong_co+reject_co+good_co==comb(len(locations),2)
    r=1e-4
    B=comb(len(locations),3)*r**3
    summary={'locations':len(locations),'two_location_pairs':comb(len(locations),2),
             'two_fault_Pauli_type_pairs':good+wrong+reject,
             'accepted_correct_pauli_pairs':good,'accepted_wrong_pauli_pairs':wrong,'rejected_pauli_pairs':reject,
             'uniform_fault_model_coefficient_accepted_correct':float(good_co),
             'uniform_fault_model_coefficient_accepted_wrong':float(wrong_co),
             'uniform_fault_model_coefficient_rejected':float(reject_co),
             'coefficient_wrong_as_exact_rational':str(wrong_co),
             'coefficient_reject_as_exact_rational':str(reject_co),
             'r_at_example':r,
             'logical_wrong_probability_up_to_two_bound':float(wrong_co)*r*r+B,
             'any_failed_or_rejected_probability_up_to_two_bound':float(wrong_co+reject_co)*r*r+B,
             'three_or_more_locations_union_bound':B,
             'scope':'Exact two-location coefficient for independent r per location and uniform nonidentity Pauli conditional on a fault, plus rigorous three-or-more-location union bound; full endpoint syndrome noiseless.'}
    (ROOT/'data'/'pair_results_r06.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
