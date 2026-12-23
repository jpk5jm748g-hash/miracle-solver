#!/usr/bin/env python3
"""QSI-24: exact infinite-temperature XXZ second-moment cross-checks.

Two independent evaluations: spectral decomposition of full H, and a
bond-orthogonality formula. Numeric tests are not substitutes for proof.
Coordinates and bonds are imported from the pre-existing integer geometry.
"""
import json
from pathlib import Path
import numpy as np
from qsi_core import Diamond, PRIM, OFF, DELTA
from itertools import product, combinations

I=np.eye(2, dtype=complex)
SZ=np.diag([.5,-.5]).astype(complex)
SP=np.array([[0,1],[0,0]], dtype=complex)
SM=SP.conj().T

def lift(n,i,op):
    t=np.ones((1,1),complex)
    for k in range(n): t=np.kron(t,op if i==k else I)
    return t

def matrix_test(n,seed):
    rng=np.random.default_rng(seed + 83*n)
    z=[lift(n,i,SZ) for i in range(n)]
    up=[lift(n,i,SP) for i in range(n)]
    down=[u.conj().T for u in up]
    bonds=sorted(set(tuple(sorted((i,(i+1)%n))) for i in range(n)))
    if n>=4: bonds += [(0,2), (1,3)]
    bonds=sorted(set(bonds))
    weights=rng.standard_normal(n)+1j*rng.standard_normal(n)
    a=sum((weights[i]*z[i] for i in range(n)),np.zeros((2**n,2**n),complex))
    diag=rng.normal(size=2**n)
    h=np.diag(diag.astype(complex))
    js=[]
    for i,j in bonds:
        jv=rng.normal()+1j*rng.normal()
        js.append(jv)
        t=up[i]@down[j]
        h-=jv*t+jv.conjugate()*t.conj().T
    evals,u=np.linalg.eigh(h)
    ae=u.conj().T@a@u
    # Spectral sum over all ordered energy pairs, normalized by 2^n Ns
    de=evals[:,None]-evals[None,:]
    prob=np.abs(ae)**2/(n*2**n)
    m0=float(np.sum(prob))
    m2=float(np.sum(de**2*prob))
    bd=float(sum(abs(jv)**2*abs(weights[i]-weights[j])**2 for (i,j),jv in zip(bonds,js))/(2*n))
    m0exact=float(sum(abs(x)**2 for x in weights)/(4*n))
    c=h@a-a@h
    trace=float(np.real(np.trace(c.conj().T@c))/(n*2**n))
    err=max(abs(m0-m0exact),abs(m2-bd),abs(trace-bd))
    assert err < 3e-10, (n,seed,err)
    return {'n':n,'seed':seed,'m0':m0,'m2':m2,'bond_expression':bd,'residual':err}

def get_pairs(d):
    pairs=[]
    for m in d.pair_masks:
        low=m & (-m)
        i=low.bit_length()-1
        j=(m^low).bit_length()-1
        assert i!=j
        pairs.append((i,j))
    assert len(pairs)==3*len(d.rxyz)
    assert len(set(pairs))==len(pairs)
    return np.array(pairs,dtype=np.int32)

# Diamond--pyrochlore coordinates in original FCC primitive units.
DV=np.array([[0,.25,.25],[.25,0,.25],[.25,.25,0],
             [.25,-.25,0],[.25,0,-.25],[0,.25,-.25]],float)


def geometry_test(L,h):
    # Independent lightweight incidence construction: avoids 2^Ns basis bitmasks
    # at large L while preserving all actual finite-cell exchange bonds.
    cells=list(product(range(L),repeat=3))
    lookup={c:i for i,c in enumerate(cells)}
    xyz=[]
    A=[]
    B=[[] for _ in cells]
    for c in cells:
        R=np.asarray(c,dtype=float)@PRIM
        tet=[]
        for a,o in enumerate(OFF):
            ei=len(xyz)
            disp=DELTA-(PRIM[a-1] if a else 0)
            xyz.append(R+.5*disp)
            tet.append(ei)
            b=tuple((c[k]-o[k])%L for k in range(3))
            B[lookup[b]].append(ei)
        A.append(tet)
    xyz=np.asarray(xyz)
    pairs=np.asarray([tuple(sorted(z)) for tet in (A+B)
                      for z in combinations(tet,2)],dtype=np.int32)
    assert len(pairs)==3*len(xyz) and len(set(map(tuple,pairs)))==len(pairs)
    if L in (2,3,4,5):
        d=Diamond(L)
        assert np.max(abs(d.rxyz-xyz))<1e-14
        assert set(map(tuple,pairs))==set(map(tuple,get_pairs(d)))
    q=(2*np.pi/L)*np.linalg.solve(PRIM,np.array(h,float))
    f=np.exp(1j*(xyz@q))
    exact=float(np.sum(np.abs(f[pairs[:,0]]-f[pairs[:,1]])**2)/(2*len(f)))
    formula=float(np.sum(np.sin(DV@q/2)**2))
    bound=float(np.dot(q,q)/16)
    assert abs(exact-formula)<2e-10,(L,h,exact,formula)
    assert exact <= bound+1e-9,(L,h,exact,bound)
    return {'L':L,'h':list(h),'Ns':len(f),'Nb':len(pairs),
            'q_norm':float(np.linalg.norm(q)),'m2_exact_J2':exact,
            'six_direction_formula_J2':formula,'sharp_isotropic_envelope_J2':bound,
            'rms_energy_J':float(2*np.sqrt(exact))}

def exact_dimer_test():
    # For f=(1,exp(i theta)) and a single exchange, m2/J^2=sin^2(theta/2).
    result=[]
    for theta in (0,np.pi/5,np.pi/2,np.pi):
        x=np.exp(1j*theta)
        bond=abs(1-x)**2/4
        exact=np.sin(theta/2)**2
        assert abs(bond-exact)<1e-14
        result.append({'theta':theta,'m0':.25,'m2_J2':exact,'mu4_J4':4*exact})
    return result

def main():
    matrix=[matrix_test(n,seed) for n in (2,4,6) for seed in range(4)]
    geo=[geometry_test(L,h) for L in (2,3,4,5,8,12,24)
         for h in ((1,0,0),(1,1,0),(1,1,1))]
    # Exact shell tensor identity, guaranteeing optimal coefficient 1/16.
    tensor=DV.T@DV
    assert np.allclose(tensor,np.eye(3)/4, atol=1e-15)
    out={'version':'QSI-24','theorem':'infinite-temperature exact two-sided second moment for microscopic XXZ',
         'scope':'all finite simple exchange graphs, arbitrary diagonal Hd and Hermitian exchange phases',
         'formula':'mu2=(1/(2 Ns)) sum_b |J_b|^2 |f_i-f_j|^2',
         'pyrochlore_uniform':'mu2=J^2 sum_{nu=1}^6 sin^2(q dot d_nu/2) <= J^2 |q|^2/16 in conventional FCC units',
         'tensor':tensor.tolist(),'max_matrix_residual':max(x['residual'] for x in matrix),
         'max_geometry_residual':max(abs(x['m2_exact_J2']-x['six_direction_formula_J2']) for x in geo),
         'matrix_tests':matrix,'geometry_tests':geo,'dimer':exact_dimer_test(),'status':'PASS'}
    base=Path(__file__).resolve().parent
    (base/'data'/'infiniteT_R24_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS QSI-24: %d independent finite-matrix tests and %d physical pyrochlore geometry tests' %(len(matrix),len(geo)))
    print('max operator-spectrum residual: %.3e' % out['max_matrix_residual'])
    print('max geometry difference: %.3e' % out['max_geometry_residual'])
    print('isotropic direction tensor = I/4: PASS')

if __name__=='__main__':main()
