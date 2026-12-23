#!/usr/bin/env python3
"""Exact R04 x-translation parity switch and forced rank-3 crossing.

Arithmetic that certifies the claim uses Python integers only: the finite
fermionic CAR matrix, monomial translation, parity basis, restricted quadratic
forms and exact Bareiss congruence. No eigensolver contributes to the proof.

In the 2x3, N=2 QWZ density-interaction model at theta_x=phi=0,
sector counts of the 3 lowest eigenlevels differ between theta_y=0 and pi:
             + parity  - parity
   zero          1          2
   pi            2          1
Together with exact endpoint spectral gaps this forces Delta_3(theta*)=0
for some theta* in (0,pi), by rank continuity of spectral projectors.
"""
import argparse, itertools, json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from exact_matrix import build_zero_twist_exact
from certify_pi_flux_exact import pi_integer_hamiltonian, STATES, INDEX
from certify_exact_bareiss import bareiss_inertia

D=66

def signed_translation_x():
    """T_x on sorted exterior-square bit states; T_x^2=I exactly."""
    perm=[None]*D; sgn=[None]*D
    for j,state in enumerate(STATES):
        mapped=[]
        for k in range(12):
            if (state>>k)&1:
                a=k%2; site=k//2; x=site%2; y=site//2
                mapped.append(2*(y*2+(x+1)%2)+a)
        sgn[j]=-1 if mapped[0]>mapped[1] else 1
        perm[j]=INDEX[(1<<mapped[0])|(1<<mapped[1])]
    for j in range(D):
        assert perm[perm[j]]==j and sgn[j]*sgn[perm[j]]==1
    return perm,sgn

def parity_basis(perm,sgn,parity):
    """Integer columns for +/- eigenvectors of the signed permutation."""
    visited=set(); cols=[]
    for j in range(D):
        if j in visited:continue
        k=perm[j]
        visited.add(j);visited.add(k)
        if k==j:
            if sgn[j]==parity: cols.append({j:1})
        else:
            assert sgn[j]==sgn[k]
            cols.append({j:1,k:parity*sgn[j]})
    return cols

def restrict_quadratic(A,B,cols):
    """Return Q^t (2H) Q and positive definite Q^t Q, over integers."""
    k=len(cols)
    ra=[[0]*k for _ in range(k)]
    im=[[0]*k for _ in range(k)]
    gram=[[0]*k for _ in range(k)]
    for a,u in enumerate(cols):
        for b,v in enumerate(cols):
            gram[a][b]=sum(x*y for i,x in u.items() for j,y in v.items() if i==j)
            ra[a][b]=sum(x*A[i][j]*y for i,x in u.items() for j,y in v.items())
            im[a][b]=sum(x*B[i][j]*y for i,x in u.items() for j,y in v.items())
    assert all(ra[i][j]==ra[j][i] and im[i][j]==-im[j][i] for i in range(k) for j in range(k))
    assert all(gram[i][j]==(0 if i!=j else (1 if len(cols[i])==1 else 2)) for i in range(k) for j in range(k))
    return ra,im,gram

def signed_realification(ra,im,gram,cut,scale=1):
    """2q*scale*(Q^t(H-cut)Q), using H=(A+iB)/(2*scale)."""
    p,q=cut.numerator,cut.denominator
    n=len(ra)
    X=[[0]*(2*n) for _ in range(2*n)]
    for i in range(n):
        for j in range(n):
            r=q*ra[i][j]-2*scale*p*gram[i][j]
            s=q*im[i][j]
            X[i][j]=r; X[i+n][j+n]=r
            X[i][j+n]=-s; X[i+n][j]=s
    assert all(X[i][j]==X[j][i] for i in range(2*n) for j in range(2*n))
    return X

def verify_commutation(A,B,perm,sgn):
    # T H T^t = H. Integer only; disjoint permutation with signs.
    for i in range(D):
        for j in range(D):
            ii,jj=perm[i],perm[j]
            assert sgn[i]*sgn[j]*A[i][j]==A[ii][jj],('real',i,j)
            assert sgn[i]*sgn[j]*B[i][j]==B[ii][jj],('imag',i,j)

def rational_y_flux_integer_matrix(a,b):
    """Exact integer 2D H for e^{-i theta}=(b-ia)^2/(a*a+b*b).

    Includes both directed x bonds on circumference two, one unordered
    density edge, all CAR signs. Only positive integers a,b are accepted.
    """
    assert 0<a<b and isinstance(a,int) and isinstance(b,int)
    den=a*a+b*b
    cos_num=b*b-a*a
    sin_num=2*a*b
    orb=12
    hr=[[0]*orb for _ in range(orb)]
    hi=[[0]*orb for _ in range(orb)]
    txr=((1,0),(0,-1)); txi=((0,1),(1,0))
    tyr=((1,1),(-1,-1))
    for y in range(3):
        for x in range(2):
            src=2*(y*2+x)
            hr[src][src]+=-2*den
            hr[src+1][src+1]+=2*den
            for dx,dy in ((1,0),(0,1)):
                dst=2*(((y+dy)%3)*2+(x+dx)%2)
                for aa in range(2):
                    for bb in range(2):
                        if dx:
                            re=den*txr[aa][bb]; im=den*txi[aa][bb]
                        else:
                            if y==2:re=cos_num*tyr[aa][bb]; im=-sin_num*tyr[aa][bb]
                            else:re=den*tyr[aa][bb]; im=0
                        hr[dst+aa][src+bb]+=re
                        hi[dst+aa][src+bb]+=im
                        hr[src+bb][dst+aa]+=re
                        hi[src+bb][dst+aa]-=im
    edges=set()
    for y in range(3):
        for x in range(2):
            r=y*2+x
            for dx,dy in ((1,0),(0,1)):
                s=((y+dy)%3)*2+(x+dx)%2
                if r!=s:edges.add(tuple(sorted((r,s))))
    A=[[0]*66 for _ in range(66)]
    B=[[0]*66 for _ in range(66)]
    hops=[(i,j,hr[i][j],hi[i][j]) for i in range(orb) for j in range(orb) if i!=j and (hr[i][j] or hi[i][j])]
    for col,state in enumerate(STATES):
        occ=[int(bool(state>>j&1)) for j in range(orb)]
        dens=[occ[2*k]+occ[2*k+1] for k in range(6)]
        onsite=sum(occ[2*k]*occ[2*k+1] for k in range(6))
        adj=sum(dens[i]*dens[j] for i,j in edges)
        A[col][col]=sum(hr[j][j]*occ[j] for j in range(orb))+2*den*(2*onsite+1*adj)
        for i,j,re,im in hops:
            if not occ[j] or occ[i]:continue
            removed=state^(1<<j)
            sign=-1 if ((state&((1<<j)-1)).bit_count()+(removed&((1<<i)-1)).bit_count())%2 else 1
            row=INDEX[removed^(1<<i)]
            A[row][col]+=sign*re
            B[row][col]+=sign*im
    assert all(A[i][j]==A[j][i] and B[i][j]==-B[j][i] for i in range(66) for j in range(66))
    return A,B,den

def main():
    pa=argparse.ArgumentParser()
    pa.add_argument('--out',default='')
    args=pa.parse_args()
    A0,B0=build_zero_twist_exact(2,3,2,2,1,-1)
    Ap,Bp=pi_integer_hamiltonian()
    perm,sgn=signed_translation_x()
    verify_commutation(A0,B0,perm,sgn)
    verify_commutation(Ap,Bp,perm,sgn)
    plus=parity_basis(perm,sgn,+1)
    minus=parity_basis(perm,sgn,-1)
    assert len(plus)+len(minus)==D
    results={'claim':'forced rank-three gap closing at some theta_y in (0,pi)',
             'model':'QWZ 2x3 N2 U2 V1 mass=-1 theta_x=phi=0',
             'Fock_dimension':66,
             'translation':'exact fermionic x permutation T_x^2=I, [T_x,H(0)]=[T_x,H(pi)]=0',
             'parity_dimensions':{'+':len(plus),'-':len(minus)},
             'endpoint_cuts':[],
             'rational_bracket_cuts':[],
             'perturbation_stability':'max(|dU|,|dV|)+2|dm| < 173/2000, translation preserved',
             'arithmetic':'integer CAR, parity columns, integer Gram and 2n-realification, exact Bareiss'}
    cases=[('zero',A0,B0,F(-33,10),{'+':1,'-':2}),
           ('pi',Ap,Bp,F(-37,10),{'+':2,'-':1}),
           ('pi',Ap,Bp,F(-33,10),{'+':2,'-':1})]
    for point,A,B,t,expected in cases:
        item={'flux':point,'threshold':str(t),'sector_counts':{},'realified_dimensions':{},'pivots':{}}
        for parity,cols in [('+',plus),('-',minus)]:
            ra,im,gram=restrict_quadratic(A,B,cols)
            mat=signed_realification(ra,im,gram,t)
            print(f'CASE {point}: {parity} parity, cut {t}, real dimension {len(mat)}',flush=True)
            cert=bareiss_inertia(mat)
            assert cert['negative']%2==0
            count=cert['negative']//2
            assert count==expected[parity],(point,str(t),parity,count)
            item['sector_counts'][parity]=count
            item['realified_dimensions'][parity]=len(mat)
            item['pivots'][parity]={'all_nonzero':cert['all_pivots_nonzero'],
                                     'all_divisions_exact':cert['all_divisions_exact'],
                                     'last_det_digits':cert['last_determinant_decimal_digits']}
        assert sum(item['sector_counts'].values())==3
        results['endpoint_cuts'].append(item)
    # Stronger enclosure using exactly rational link phases. Their angles
    # need no transcendental evaluation: theta=2 atan(a/b), and the strict
    # ordering a/b follows from rational arithmetic. All matrix entries
    # are exact integers after clearing denominator a^2+b^2.
    bracket=[(3,16,F(-13203,4000),{'+':1,'-':2}),
             (4,21,F(-3301,1000),{'+':2,'-':1})]
    for a,b,cut,expected in bracket:
        A,B,den=rational_y_flux_integer_matrix(a,b)
        verify_commutation(A,B,perm,sgn)
        item={'theta_y':f'2 atan({a}/{b})','phase_cos':str(F(b*b-a*a,den)),
              'phase_sin':str(F(2*a*b,den)), 'matrix_scale_2H':den,
              'cutoff':str(cut),'sector_counts':{},'realified_dimensions':{},'pivots':{}}
        for parity,cols in [('+',plus),('-',minus)]:
            ra,im,gram=restrict_quadratic(A,B,cols)
            mat=signed_realification(ra,im,gram,cut,scale=den)
            print(f'BRACKET {a}/{b}, parity {parity}, cut {cut}, size {len(mat)}',flush=True)
            cert=bareiss_inertia(mat)
            assert cert['negative']%2==0
            count=cert['negative']//2
            assert count==expected[parity],(a,b,parity,count)
            item['sector_counts'][parity]=count
            item['realified_dimensions'][parity]=len(mat)
            item['pivots'][parity]={'all_nonzero':cert['all_pivots_nonzero'],
                                    'all_divisions_exact':cert['all_divisions_exact'],
                                    'last_det_digits':cert['last_determinant_decimal_digits']}
        assert sum(item['sector_counts'].values())==3
        results['rational_bracket_cuts'].append(item)
    results['certified_crossing_bracket']='(2 atan(3/16), 2 atan(4/21))'
    results['endpoint_rank3_sector_counts']={'zero':{'+':1,'-':2},'pi':{'+':2,'-':1}}
    results['pi_gap3_strictly_greater_than']='2/5'
    results['previous_zero_gap3_strictly_greater_than']='173/1000'
    results['forced_crossing_certified']=True
    print(json.dumps(results,indent=2))
    if args.out:Path(args.out).write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':main()
