#!/usr/bin/env python3
"""R03 fully integer certificates: 2x3 N=2 ground-state flux crossing.

ZERO and PI y flux are represented exactly as +1/-1 seam factors.
Proof path: CAR matrix -> projective translation and C2 symmetry ->
integer Bareiss inertias at four rational thresholds -> integer Rayleigh vector.
Numerical eigenvectors are NEVER used in this verifier.
"""
from fractions import Fraction
from pathlib import Path
import argparse, itertools, json
import numpy as np
from exact_matrix import build_zero_twist_exact, realification_integer_shift
from certify_exact_bareiss import bareiss_inertia

LX,LY,N,U,V=2,3,2,2,1
D=2*LX*LY
STATES=[sum(1<<j for j in c) for c in itertools.combinations(range(D),N)]
INDEX={s:k for k,s in enumerate(STATES)}
assert len(STATES)==66


def pi_integer_hamiltonian():
    """Generate 2H(pi) over Z[i] directly from CAR and local hops."""
    hr=[[0]*D for _ in range(D)]
    hi=[[0]*D for _ in range(D)]
    # 2 T_x=sz + i sx, 2 T_y=sz+i sy
    txr=((1,0),(0,-1)); txi=((0,1),(1,0))
    tyr=((1,1),(-1,-1)); tyi=((0,0),(0,0))
    for y in range(LY):
        for x in range(LX):
            source=2*(y*LX+x)
            hr[source][source]+=-2
            hr[source+1][source+1]+=2
            for dx,dy,tr,ti in ((1,0,txr,txi),(0,1,tyr,tyi)):
                dest=2*(((y+dy)%LY)*LX+(x+dx)%LX)
                phase=-1 if dy==1 and y==LY-1 else 1
                for a in range(2):
                    for b in range(2):
                        re=phase*tr[a][b]; im=phase*ti[a][b]
                        hr[dest+a][source+b]+=re
                        hi[dest+a][source+b]+=im
                        hr[source+b][dest+a]+=re
                        hi[source+b][dest+a]-=im
    edges=set()
    for y in range(LY):
        for x in range(LX):
            a=y*LX+x
            for dx,dy in ((1,0),(0,1)):
                b=((y+dy)%LY)*LX+(x+dx)%LX
                if a!=b: edges.add(tuple(sorted((a,b))))
    A=[[0]*66 for _ in range(66)]
    B=[[0]*66 for _ in range(66)]
    hops=[(i,j,hr[i][j],hi[i][j]) for i in range(D) for j in range(D)
          if i!=j and (hr[i][j] or hi[i][j])]
    for p,s in enumerate(STATES):
        occ=[int(bool(s&(1<<j))) for j in range(D)]
        density=[occ[2*k]+occ[2*k+1] for k in range(LX*LY)]
        A[p][p]=sum(hr[j][j]*occ[j] for j in range(D)) + 2*(U*sum(occ[2*k]*occ[2*k+1] for k in range(LX*LY)) + V*sum(density[i]*density[j] for i,j in edges))
        for i,j,re,im in hops:
            if not occ[j] or occ[i]:continue
            removed=s^(1<<j)
            sign=-1 if ((s&((1<<j)-1)).bit_count()+(removed&((1<<i)-1)).bit_count())%2 else 1
            q=INDEX[removed^(1<<i)]
            A[q][p]+=sign*re;B[q][p]+=sign*im
    assert all(A[i][j]==A[j][i] and B[i][j]==-B[j][i] for i in range(66) for j in range(66))
    return A,B


def monomial_action(kind):
    """Second-quantized exact pi-flux translation S or inversion R."""
    perm=[];phase=[]
    for s in STATES:
        mapped=[];sign=1
        for z in range(D):
            if not (s>>z)&1:continue
            a=z%2;site=z//2;x=site%LX;y=site//LX
            if kind=='S':
                xx,yy=x,(y+1)%LY
                sign*= -1 if y==LY-1 else 1
            elif kind=='R':
                xx,yy=(-x)%LX,(-y)%LY
                sign*=(-1 if y!=0 else 1)*(-1 if a else 1)
            else:raise ValueError(kind)
            mapped.append(2*(yy*LX+xx)+a)
        if mapped[0]>mapped[1]:sign=-sign
        perm.append(INDEX[sum(1<<j for j in mapped)])
        phase.append(sign)
    assert sorted(perm)==list(range(66))
    return perm,phase


def monomial_mat(action):
    perm,phase=action
    arr=np.zeros((66,66),dtype=np.int64)
    for j,(i,s) in enumerate(zip(perm,phase)):arr[i,j]=s
    return arr


def exact_rayleigh(A,B,wr,wi,threshold):
    numerator=0
    nr,dr=threshold.numerator,threshold.denominator
    for i in range(66):
        ri=int(wr[i]); ii=int(wi[i])
        for j in range(66):
            r=dr*A[i][j]-(2*nr if i==j else 0)
            im=dr*B[i][j]
            x=int(wr[j]);y=int(wi[j])
            numerator+=ri*(r*x-im*y)+ii*(r*y+im*x)
    assert numerator%2==0
    return numerator


def inertia_at(A,B,thr):
    m=realification_integer_shift(A,B,thr.numerator,thr.denominator)
    out=bareiss_inertia(m)
    assert out['positive']+out['negative']==132
    assert out['negative']%2==0
    return {'cutoff':str(thr),'complex_negative_count':out['negative']//2,
            'real_negative_count':out['negative'],'real_positive_count':out['positive'],
            'exact_divisions':out['all_divisions_exact'],
            'last_determinant_digits':out['last_determinant_decimal_digits']}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--witness',default=str(Path(__file__).resolve().parent.parent/'results/pi_projected_witness.json'))
    ap.add_argument('--out',default='')
    args=ap.parse_args()
    A0,B0=build_zero_twist_exact(LX,LY,N,U,V,-1)
    A,B=pi_integer_hamiltonian()
    S=monomial_mat(monomial_action('S'))
    R=monomial_mat(monomial_action('R'))
    Ir=np.eye(66,dtype=np.int64)
    AR=np.array(A,dtype=np.int64); AI=np.array(B,dtype=np.int64)
    assert np.array_equal(S.T@S,Ir) and np.array_equal(R.T@R,Ir)
    assert np.array_equal(S@S@S,Ir) and np.array_equal(R@R,Ir)
    assert np.array_equal(R@S@R.T,S.T)
    for op in (S,R):
        assert np.array_equal(op@AR@op.T,AR) and np.array_equal(op@AI@op.T,AI)
    with open(args.witness,encoding='utf-8') as f: wit=json.load(f)
    vr=np.zeros(66,dtype=np.int64)
    vi=np.zeros(66,dtype=np.int64)
    for j,re,im in wit['integer_sparse_vector']:
        assert 0<=j<66 and vr[j]==0 and vi[j]==0
        vr[j]=int(re);vi[j]=int(im)
    Pnon0=2*Ir-S-S@S
    wr=Pnon0@vr; wi=Pnon0@vi
    assert np.any(wr) or np.any(wi)
    assert np.array_equal((Ir+S+S@S)@wr,np.zeros(66,dtype=np.int64))
    assert np.array_equal((Ir+S+S@S)@wi,np.zeros(66,dtype=np.int64))
    # 2I-S-S^2 is 3 times the spectral projection onto both nontrivial S sectors.
    ray=exact_rayleigh(A,B,wr,wi,Fraction(-107,25))
    assert ray<0,ray
    res={'model':'QWZ 2x3 N=2 U=2 V=1, zero x and phi flux',
         'matrix_dimension_complex':66,'algebra':'Z[i] integer CAR and monomial symmetries',
         'projective_symmetry':{'S_cubed':'identity on N=2','R_squared':'identity',
             'R S R^-1':'S^-1','both_commute_with_pi_H':True},
         'origin':[],'pi_flux':[],'trial_vector':{'support':int(np.count_nonzero(vr+1j*vi)),
         'projected_support':int(np.count_nonzero(wr+1j*wi)),
         'nontrivial_translation_projector':'3P_nontriv=2I-S-S^2',
         'Rayleigh_shift_threshold':'-107/25',
         'projected_integer_Rayleigh_numerator':str(ray),
         'strictly_negative':True},
         'theorem':'origin unique ground Delta1>7/5; at theta_y=pi exactly twofold ground Delta2>107/200; pi pair is exchanged by exact flux-translation inversion'}
    for thr in (Fraction(-24,5),Fraction(-17,5)):
        inf=inertia_at(A0,B0,thr)
        assert inf['complex_negative_count']==1
        res['origin'].append(inf)
    for thr in (Fraction(-107,25),Fraction(-749,200)):
        inf=inertia_at(A,B,thr)
        assert inf['complex_negative_count']==2
        res['pi_flux'].append(inf)
    print(json.dumps(res,indent=2))
    if args.out: Path(args.out).write_text(json.dumps(res,indent=2)+'\n')

if __name__=='__main__':main()
