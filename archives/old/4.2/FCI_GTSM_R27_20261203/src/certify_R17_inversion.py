#!/usr/bin/env python3
"""Exact signed CAR inversion covariance and involutions on the 3x4 Fock space.
This checks the symmetry interface only, not existence of a global Chern bundle.
"""
import json
import numpy as np
import certify_R17_half_flux as h
import certify_R16_momentum_blocks as r

def inv(s):
    js=[j for j in range(24) if s>>j&1]
    ks=[2*((-(j//2//3))%4*3+(-(j//2%3))%3)+j%2 for j in js]
    # x->-x, y->-y, with internal sigma_z.
    invs=sum(ks[a]>ks[b] for a in range(4) for b in range(a+1,4))
    sg=(-1)**(invs+sum(j%2 for j in js))
    return r.INDEX[sum(1<<k for k in ks)],sg

def main():
    ps,sg=map(np.array,zip(*(inv(s) for s in r.ST)))
    assert np.array_equal(ps[ps],np.arange(r.D)) and np.all(sg[ps]*sg==1)
    def conj(A): return A[ps,:][:,ps].multiply(sg[:,None]).multiply(sg[None,:]).tocsr()
    A,B=h.scaled_h(); h.v=-h.v
    C,D=h.scaled_h(); h.v=-h.v
    assert (conj(A)-C).nnz==0 and (conj(B)-D).nnz==0
    for axis,L in [(0,3),(1,4)]:
        coord=lambda j:(j//2%3) if axis==0 else (j//2//3)
        exp=np.array([sum(coord(j) for j in range(24) if s>>j&1)%L for s in r.ST])
        assert np.all((exp[ps]+exp)%L==0)
        step=(1,0) if axis==0 else (0,1)
        pin,sign=map(np.array,zip(*(r.translate(s,*step) for s in r.ST)))
        back,bs=map(np.array,zip(*(r.translate(s,-step[0],-step[1]) for s in r.ST)))
        assert np.array_equal(ps[pin],back[ps])
        assert np.array_equal(sg[pin]*sign,bs[ps]*sg)
        assert np.all((exp[pin]-exp-r.N)%L==0)
    out={'status':'PASS','dimension':r.D,'exact_inversion_square':True,'rational_flux_covariance':True,'large_gauge_inversion_modular_exponents':True,'translation_inversion_exact':True,'scope':'symmetry identities only; no global rank-three Chern integer certified'}
    (r.ROOT/'results/R17_inversion.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS: exact CAR inversion and gauge identities in 10626D')
if __name__=='__main__':main()
