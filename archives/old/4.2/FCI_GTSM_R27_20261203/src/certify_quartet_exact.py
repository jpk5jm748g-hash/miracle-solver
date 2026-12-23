#!/usr/bin/env python3
"""R02: stand-alone exact-integer, finite-volume 3x3 ground-quartet certificate.

Input: results/quartet_integer_witness.npz (integer vectors Q_R,Q_I),
       src/exact_matrix.py (independent CAR Hamiltonian generator).
No floating-point eigensolver or numerical spectral assertion is used by this verifier.
Every integer matmul uses int64 with a proven upper bound on ALL partial sums;
strict diagonal dominance, exact covariance, and Rayleigh signs use integers.
"""
import argparse, itertools, json, math
from pathlib import Path
import numpy as np
from exact_matrix import build_zero_twist_exact

L = 3
N = 3
DIM = math.comb(18, 3)
BASE = Path(__file__).resolve().parent.parent

def states_and_actions():
    states = [sum(1 << j for j in picks) for picks in itertools.combinations(range(18), N)]
    assert len(states) == DIM
    index = {state: k for k, state in enumerate(states)}
    def action(kind):
        perm = []
        phase = []
        for state in states:
            picked = [k for k in range(18) if (state >> k) & 1]
            mapped = []
            orbital_phase = 0
            for z in picked:
                a = z % 2; site = z // 2; x = site % L; y = site // L
                if kind == 'x':  xx, yy = (x+1) % L, y
                elif kind == 'y': xx, yy = x, (y+1) % L
                elif kind == 'r': xx, yy = (-y) % L, x; orbital_phase += a
                else: raise ValueError(kind)
                mapped.append(2 * (yy * L + xx) + a)
            parity = sum(mapped[i] > mapped[j] for i in range(N) for j in range(i+1, N)) % 2
            perm.append(index[sum(1 << j for j in mapped)])
            phase.append((2 * parity + orbital_phase) % 4)
        perm = np.array(perm, dtype=np.int64)
        phase = np.array(phase, dtype=np.int64)
        assert sorted(perm.tolist()) == list(range(DIM))
        return perm, phase
    return {kind: action(kind) for kind in ('x', 'y', 'r')}

def covariance_exact(HR, HI, actions):
    for kind, (perm, phase) in actions.items():
        alpha = (phase[:, None] - phase[None, :]) % 4
        expectR = np.select((alpha == 0, alpha == 1, alpha == 2, alpha == 3),
                            (HR, -HI, -HR, HI))
        expectI = np.select((alpha == 0, alpha == 1, alpha == 2, alpha == 3),
                            (HI, HR, -HI, -HR))
        assert np.array_equal(HR[np.ix_(perm,perm)], expectR), f'{kind}: real symmetry broken'
        assert np.array_equal(HI[np.ix_(perm,perm)], expectI), f'{kind}: imag symmetry broken'
    px,fx=actions['x']; py,fy=actions['y']; pr,fr=actions['r']
    assert np.array_equal(pr[px],py[pr])
    assert np.array_equal((fr[px]+fx)%4, (fy[pr]+fr)%4)
    assert np.array_equal(pr[py],px[px[pr]])
    assert np.array_equal((fr[py]+fy)%4, (fx[px[pr]]+fx[pr]+fr)%4)
    assert np.array_equal(px[py],py[px])
    assert np.array_equal((fx[py]+fy)%4, (fy[px]+fx)%4)
    return True

def int_inertia_congruence(HR, HI, qr, qi, num, den):
    """Certify inertia(H-num/den) with exact integer B=Q^* A Q.
    A = den*(2H) - 2*num I, Q=qr + i qi, not necessarily unitary.
    """
    assert den>0
    ar = den*HR.copy(); ai = den*HI.copy()
    np.fill_diagonal(ar, ar.diagonal()-2*num)
    sum_A = sum(abs(int(z)) for z in ar.ravel()) + sum(abs(int(z)) for z in ai.ravel())
    maxQ = max(int(abs(qr).max()),int(abs(qi).max()))
    # Every intermediate partial sum in FOUR matrix products and final sums:
    # |Re Q*AQ|,|Im Q*AQ| <= 2 maxQ^2 sum_{a,b}(|A_R|+|A_I|).
    conservative_bound = 2*maxQ*maxQ*sum_A
    assert conservative_bound < 2**63-1, 'int64 operation not proven overflow-free'
    yr = ar@qr - ai@qi
    yi = ar@qi + ai@qr
    br = qr.T@yr + qi.T@yi
    bi = qr.T@yi - qi.T@yr
    assert np.array_equal(br, br.T), 'exact B must be Hermitian'
    assert np.array_equal(bi, -bi.T), 'exact B must be Hermitian'
    assert not np.any(np.diag(bi)), 'imaginary diagonal must vanish'
    signs=[]; min_margin=None; max_radius=0
    for i in range(DIM):
        d=int(br[i,i])
        r=sum(abs(int(br[i,j]))+abs(int(bi[i,j])) for j in range(DIM) if j!=i)
        margin=abs(d)-r
        assert margin>0, f'diagonal dominance fails at row {i}: {margin}'
        min_margin=margin if min_margin is None else min(min_margin,margin)
        max_radius=max(max_radius,r)
        signs.append(int(d<0))
    assert sum(signs)==4, 'expected exactly four negative modes'
    return {'threshold':f'{num}/{den}', 'negative_inertia':sum(signs),
            'positive_inertia':DIM-sum(signs), 'zero_inertia':0,
            'minimum_integer_diagonal_dominance_margin':str(min_margin),
            'max_row_offdiagonal_L1_radius':str(max_radius),
            'int64_partial_sum_upper_bound':str(conservative_bound),
            'all_divisions_exact':True}

def apply_action(action, vr, vi):
    perm, phase = action
    outR=np.empty_like(vr);outI=np.empty_like(vi)
    r=np.choose(phase,(vr,-vi,-vr,vi));i=np.choose(phase,(vi,vr,-vi,-vr))
    outR[perm]=r;outI[perm]=i
    return outR,outI

def S3(action,vr,vi):
    rr,ii=apply_action(action,vr,vi)
    r2,i2=apply_action(action,rr,ii)
    return vr+rr+r2,vi+ii+i2

def exact_corner_rayleigh(HR,HI,qr,qi,actions):
    # 9 P_corner=(3I-Sx)(3I-Sy), where Si=I+Ti+Ti^2.
    vr=qr[:,0].copy();vi=qi[:,0].copy()
    syR,syI=S3(actions['y'],vr,vi)
    ur,ui=3*vr-syR,3*vi-syI
    sxR,sxI=S3(actions['x'],ur,ui)
    wr,wi=3*ur-sxR,3*ui-sxI
    for group in ('x','y'):
        r,i=S3(actions[group],wr,wi)
        assert not np.any(r) and not np.any(i), 'not exact corner-sector projection'
    assert np.any(wr) or np.any(wi)
    # Exact arbitrary-precision integer Rayleigh expectation, no int64 overflow.
    den,num=20,-117 # threshold -5.85
    value=0
    for i in range(DIM):
        ri=int(wr[i]); ii=int(wi[i])
        for j in range(DIM):
            r=den*int(HR[i,j]) + ((-2*num) if i==j else 0)
            a=den*int(HI[i,j])
            if r or a:
                x=int(wr[j]); y=int(wi[j])
                value += ri*(r*x-a*y)+ii*(r*y+a*x)
    assert value<0, 'no below-threshold corner trial vector'
    return {'corner_projection_formula':'9Pcorner=(3I-Sx)(3I-Sy)',
            'Sx_w_equals_zero_exact':True,'Sy_w_equals_zero_exact':True,
            'nonzero_integer_witness':True,
            'rayleigh_numerator_at_minus_5p85':str(value),
            'rayleigh_numerator_strictly_negative':True}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--witness',default=str(BASE/'results/quartet_integer_witness.npz'))
    ap.add_argument('--out',default='')
    args=ap.parse_args()
    data=np.load(args.witness,allow_pickle=False)
    qr=np.asarray(data['QR'],dtype=np.int64)
    qi=np.asarray(data['QI'],dtype=np.int64)
    assert qr.shape == qi.shape == (DIM,DIM)
    hr,hi=build_zero_twist_exact(L,L,N,U=2,V=1)
    hr=np.asarray(hr,dtype=np.int64);hi=np.asarray(hi,dtype=np.int64)
    assert np.array_equal(hr,hr.T) and np.array_equal(hi,-hi.T)
    actions=states_and_actions()
    covariance_exact(hr,hi,actions)
    tminus=int_inertia_congruence(hr,hi,qr,qi,-117,20)
    tplus=int_inertia_congruence(hr,hi,qr,qi,-123,25)
    corner=exact_corner_rayleigh(hr,hi,qr,qi,actions)
    output={'system':'3x3, N=3, U=2, V=1, zero twists',
            'hilbert_dimension':DIM, 'field':'Gaussian integers Z[i] and rational thresholds',
            'symmetry':'Tx, Ty, C4 all exact; C4 conjugates Tx to Ty and Ty to Tx^-1',
            'tminus':tminus,'tplus':tplus,'corner':corner,
            'result_exact':'lambda1=lambda2=lambda3=lambda4 < -5.85; lambda5 > -4.92; gap4>93/100'}
    result=json.dumps(output,indent=2)+'\n'
    print(result)
    if args.out: Path(args.out).write_text(result)
if __name__=='__main__':main()
