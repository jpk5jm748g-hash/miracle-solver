#!/usr/bin/env python3
"""Exact dimer/eta-state/current-norm formula tests and experimental unit conversions.
Finite Fock tests are floating point; analytical formula proofs in manuscript.
"""
import math,json,csv
from fractions import Fraction
from pathlib import Path
import numpy as np
import sympy as sy
from scipy.constants import h,c,e
from scipy.linalg import eigvalsh
from verify_r6 import model,ham
import verify_r5 as R5
from verify_r2 import move,bits
OUT=Path('results')
def eta_test(shape,M,U=8.):
    m=model(shape,M,M,U=U);V=m['n'];coords=list(np.ndindex(*shape));sgn=[(-1)**sum(x) for x in coords]
    psi=np.array([math.prod(sgn[j] for j in range(V) if u>>j&1)/math.sqrt(math.comb(V,M)) if u==d else 0 for u,d in m['states']],complex)
    H=ham(m,0);J=-m['hs'];K=-m['hc'];j=J@psi;norm2=float(np.vdot(j,j).real);expected=8*M*(V-M)/(V-1);D=2*norm2/(V*U)
    result=dict(shape=shape,V=V,M=M,dimension=m['dim'],eta_eigen_residual=float(np.linalg.norm(H@psi-U*M*psi)),current_eigen_residual=float(np.linalg.norm(H@j-U*(M-1)*j)),current_norm_squared=norm2,exact_formula=expected,diamagnetic=float(np.vdot(psi,K@psi).real),D=D)
    assert result['eta_eigen_residual']<1e-10 and result['current_eigen_residual']<1e-10 and abs(norm2-expected)<1e-10 and abs(result['diamagnetic'])<1e-10
    return result
def dimer():
    U=8.;t=1.;formula=[0,-t,(U-math.sqrt(U*U+16*t*t))/2,U-t,2*U];out=[]
    for N in range(5):
        best=1e6
        for up in range(3):
            dn=N-up
            if not 0<=dn<=2:continue
            basis=[(u,v) for u in bits(2,up) for v in bits(2,dn)];ix={x:i for i,x in enumerate(basis)};H=np.zeros((len(basis),len(basis)))
            for i,(u,v) in enumerate(basis):
                H[i,i]=U*(u&v).bit_count()
                for x,y in [(0,1),(1,0)]:
                    for spin,b in enumerate((u,v)):
                        r=move(b,y,x)
                        if r:
                            z,sgn=r;H[ix[(z,v) if spin==0 else (u,z)],i]-=t*sgn
            best=min(best,eigvalsh(H)[0])
        assert abs(best-formula[N])<1e-12;out.append(float(best))
    # Independent min-plus convolution across multiple dimers.
    sums=[0.];gaps=[]
    for k in range(1,33):
        new=[min(sums[N-j]+out[j] for j in range(5) if 0<=N-j<len(sums)) for N in range(4*k+1)];sums=new;gap=sums[2*k-1]+sums[2*k+1]-2*sums[2*k];gaps.append(gap);assert abs(gap-(math.sqrt(U*U+16*t*t)-2*t))<1e-10
    return dict(local_energies=out,charge_gap=math.sqrt(U*U+16*t*t)-2*t,neutral_singlet_triplet_gap=(math.sqrt(U*U+16*t*t)-U)/2,checked_array_sizes=[1,32],max_gap_error=float(max(abs(x-(math.sqrt(U*U+16*t*t)-2*t)) for x in gaps)))
def main():
    q=R5.build_integer_data();C=q['hc'];S=sy.I*q['bs'];assert C*S==S*C;Q=C*C+S*S;assert Q*(Q-32*sy.eye(6))==sy.zeros(6);assert Q.trace()==128
    # Ground root lower/upper isolation in exact rational arithmetic.
    roots=q['h0'].charpoly().as_poly().intervals(eps=sy.Rational(1,10**14));lo,hi=map(Fraction, map(str,roots[0][0]));dmin=Fraction('0.2449288201493057')-Fraction(1,10**6);Wmin=-4+32*dmin-hi;Fmin=Wmin**2/Fraction(20*32);assert Fmin>0
    with (OUT/'r7_control_nodes.csv').open() as f:ns=[Fraction(x['peierls_phase']) for x in csv.DictReader(f)];F7=Fraction(12,5)*sum((a-b)**2 for a,b in zip(ns,ns[1:]))
    lam=610e-9;photon=h*c/lam;expdata=[dict(fluence_mJ_cm2=x,fluence_J_m2=10*x,incident_photons_m2=10*x/photon,energy_density_upper_J_m3=10*x/45e-9,photon_density_equiv_upper_m3=10*x/photon/45e-9) for x in (10,29)]
    data=dict(dimer=dimer(),eta_tests=[eta_test((4,),2),eta_test((4,2,2),1),eta_test((4,2,2),2)],eta_bulk_D_half_filling=4/8,exact_current_norm_squared=32,ground_root_interval=[str(lo),str(hi)],target_tolerance=1e-6,exact_field_lower=str(Fmin),field_lower=float(Fmin),field_upper_R7=float(F7),experimental=dict(wavelength_nm=610,photon_energy_eV=photon/e,film_nm=45,source='Brahms et al., Nat. Commun. 16, 3714 (2025), doi:10.1038/s41467-025-58895-z',data=expdata),all_assertions_passed=True)
    (OUT/'r8_bulk.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2),flush=True)
if __name__=='__main__':main()
