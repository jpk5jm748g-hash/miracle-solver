#!/usr/bin/env python3
"""Exact native ion XX+, S, H propagation and fault cones.

The seven-gate CX compilation is unitary-exact, but hardware noise is
still assumed to be a Pauli fault after one native Clifford location.
"""
from collections import Counter
from pathlib import Path
import json
from math import comb
import certify_r06 as C
ROOT=Path(__file__).resolve().parent.parent

def main():
    R=C.analyze(True,native=True)
    compiled=C.analyze(True,native=False)
    assert len(R['locations'])==284
    assert len(R['faults'])==1236
    assert R['max_unflag_equiv_weight']<=1
    assert R['max_flag_equiv_weight']<=2
    assert len(R['ambiguous'])==0,R['ambiguity_example']
    # The compiled recovery table is sufficient for every microscopic fault:
    for f in R['faults']:
        key=C.complete_signature(f)
        assert key in compiled['keys']
        assert C.coset(f.data) in compiled['keys'][key]
    assert R['fanout_total']<=7
    assert R['gmax']>=compiled['gmax']
    # independent location-failure (regardless of its fault Pauli type)
    r=1e-4
    result={'native_compilation':'each CX = Hc, XX+(c,t), Hc, Ht, S_c, S_t, Ht',
       'counts_by_native_location_kind':dict(Counter(loc.kind for _,loc in R['locations'])),
       'native_fault_locations':len(R['locations']),
       'native_single_pauli_fault_variants':len(R['faults']),
       'data_coset_ambiguities':len(R['ambiguous']),
       'max_reduced_weight_no_flag':R['max_unflag_equiv_weight'],
       'max_reduced_weight_with_flag':R['max_flag_equiv_weight'],
       'decoder_keys':len(R['keys']),
       'event_bit_w_max':R['fanout_total'],
       'detector_only_w_max':R['fanout_syndrome'],
       'detector_cones_current_previous_total':R['detector_cones'],
       'backward_witness_cone_g_max':R['gmax'],
       'single_fault_bound_native':comb(len(R['locations']),2),
       'logical_failure_upper_at_location_r_1e_minus_4':comb(len(R['locations']),2)*r*r,
       'scope':'Native Clifford ion-gate compilation; exact Pauli faults after each gate; finite one-round, perfect endpoint syndrome, no ion-photon transducer or full many-round threshold guarantee.'}
    (ROOT/'data'/'results_native_r06.json').write_text(json.dumps(result,indent=2)+'\n')
    msg=f"{len(R['locations'])} native physical fault locations, {len(R['faults'])} Pauli variants, 0 ambiguous cosets, g={R['gmax']}, w={R['fanout_total']} -- native exact unitary compilation conditional on Pauli noise."
    (ROOT/'data'/'TEST_NATIVE_R06.txt').write_text(msg+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
