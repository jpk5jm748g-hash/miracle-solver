#!/usr/bin/env python3
"""Exact arithmetic benchmark, no third-party libraries. Not a material prediction."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

def solve(A,b):
    M=[list(map(F,r))+[F(v)] for r,v in zip(A,b)]; n=len(b)
    for j in range(n):
        k=next(i for i in range(j,n) if M[i][j]); M[j],M[k]=M[k],M[j]
        z=M[j][j]; M[j]=[x/z for x in M[j]]
        for i in range(n):
            if i!=j:
                z=M[i][j]; M[i]=[a-z*c for a,c in zip(M[i],M[j])]
    return [r[-1] for r in M]

def optical(gh,gp):
    # PEC-backed quarter-wave lossless spacer, equal incident/spacer impedance.
    # Normalized admittance of spacer is zero at resonance. Independent boundary solve.
    g=gh+gp
    r,E=solve([[1,-1],[1,g]],[-1,1]) # 1+r=E, 1-r=gE
    R=r*r; Ah=gh*E*E; Ap=gp*E*E
    assert R+Ah+Ap==1 and E==1+r and 1-r==g*E
    assert Ah+Ap==4*g/(1+g)**2
    return dict(r=r,E=E,R=R,T=F(0),diffuse_scattering=F(0),Ah=Ah,Ap=Ap,A=Ah+Ap)

def kinetics(rates, source):
    h,d,l,s,m,c,b=map(F,rates)
    A=[[h+d+l,-d,-h],[0,s+m,-s],[0,0,c+b]]
    p=solve(A,[0,0,c]); n=solve(list(map(list,zip(*A))),list(source))
    inj=h*n[0]+s*n[1]; success=c*n[2]
    losses=[l*n[0],m*n[1],b*n[2]]
    assert all(F(0)<=x<=1 for x in p) and all(x>=0 for x in n)
    assert sum(source)==success+sum(losses)
    assert success==sum(a*x for a,x in zip(source,p))
    return dict(p=p,n=n,injection=inj,success=success,losses=losses,
                mean_residence=[1/(h+d+l),1/(s+m),1/(c+b)])

def residual(p,r):
    h,d,l,s,m,c,b=r; H,L,C=p
    return [d*(L-H)+h*(C-H)-l*H,s*(C-L)-m*L,c*(1-C)-b*C]

def robust(source):
    nominal=[3,2,1,1,3,2,1]
    intervals=[(F(9,10)*x,F(11,10)*x) for x in nominal]
    # Monotone triangular equations give componentwise extrema; independently
    # verify all interval corners for the two Bellman inequalities.
    lo=kinetics([a for a in (intervals[0][0],intervals[1][1],intervals[2][1],intervals[3][0],intervals[4][1],intervals[5][0],intervals[6][1])],source)['p']
    hi=kinetics([a for a in (intervals[0][1],intervals[1][0],intervals[2][0],intervals[3][1],intervals[4][0],intervals[5][1],intervals[6][0])],source)['p']
    for corner in product(*intervals):
        assert all(x>=0 for x in residual(lo,corner))
        assert all(x<=0 for x in residual(hi,corner))
    a=sum(x*y for x,y in zip(source,lo)); b=sum(x*y for x,y in zip(source,hi))
    return dict(p_lo=lo,p_hi=hi,success_lo=a,success_hi=b,corners_checked=128)

def transport(N,J):
    # 1D steady diffusion, c(0)=cb, outward reaction flux -D dc/dx=J.
    D=F(1); L=F(1); cb=F(1,4); kmax=F(1); dx=L/N
    # Independent finite-volume reconstruction from fixed boundary and face flux.
    cs=[cb]
    for i in range(N): cs.append(cs[-1]-J*dx/D)
    assert all(D*(cs[i]-cs[i+1])/dx==J for i in range(N))
    cap=cb/(L/D+1/kmax); keff=J/cs[-1]
    assert 0<=J<=cap and 0<=keff<=kmax
    return dict(N=N,c_surface=cs[-1],capacity=cap,k_effective=keff,
                max_balance_residual=max(abs(D*(cs[i]-cs[i+1])/dx-J) for i in range(N)))

def sphere_static(eps_re,eps_im):
    # electrostatic sphere, background eps=1; exact complex algebra via rational pairs
    a,b=eps_re,eps_im; den=(a+2)**2+b*b
    # E_inside/E0 = 3/(eps+2); |E|^2 and Im[(eps-1)/(eps+2)]
    e2=9/den; im_alpha=3*b/den
    assert b*e2==3*im_alpha
    return dict(epsilon=[a,b],field_intensity=e2,Im_polarizability_over_4piR3=im_alpha,
                absorption_material_factor=( (a-1)**2+b*b )/b)

def main():
    o=optical(F(3,5),F(2,5)); q=[o['Ah']*F(3,4),o['Ah']*F(1,4),F(0)]
    k=kinetics([3,2,1,1,3,2,1],q); u=robust(q)
    z=2; Nprod=k['success']/z; Ephot=F(5,2); dg=F(2); dh=F(9,4)
    assert Nprod==F(1,10)
    t=[transport(N,Nprod) for N in [4,16,64,256]]
    assert all(x['c_surface']==F(3,20) for x in t)
    G=Nprod*dg; H=Nprod*dh; Pabs=Ephot*o['A']; Ppar=Ephot*o['Ap']; Phot=Ephot*o['Ah']; Qhot=Phot-H
    # An explicitly assigned excitation-energy ledger: H,L=Ephot; C=5/4;
    # success stores dh/z per credit; downhill H->L is energy-neutral redistribution.
    Ec=F(5,4); energies=[Ephot,Ephot,Ec]
    resolved_heat=dict(H_failure=k['losses'][0]*Ephot,L_failure=k['losses'][1]*Ephot,
        injection_relaxation=k['injection']*(Ephot-Ec),C_recombination=k['losses'][2]*Ec,
        productive_relaxation=k['success']*(Ec-dh/z))
    assert sum(resolved_heat.values())==Qhot and all(v>=0 for v in resolved_heat.values())
    Q=Ppar+Qhot; T0Sgen=Ephot-G # ideal work-like illumination, ambient heat sink
    assert Q+H==Pabs and T0Sgen==Q+(H-G)
    lo=u['success_lo']/z; hi=u['success_hi']/z
    assert hi<=t[-1]['capacity'] # benchmark adjustable surface reaction, enough supply throughout
    # Exact on-grid optical optimization: equality at g=1 also proved analytically.
    sweep=[]
    for i in range(1,401):
        g=F(i,100); v=optical(g*F(3,5),g*F(2,5)); sweep.append((v['Ah'],g))
    assert max(sweep)==(F(3,5),F(1))
    result=dict(scope='synthetic exact benchmark; no actual material or geometry inferred',
        optical=o,quasistatic_sphere=sphere_static(F(-2),F(1)),
        source=q,kinetics=k,robust=u,transport=t,
        product_rate=Nprod,incident_quantum_yield=Nprod,absorbed_quantum_yield=Nprod/o['A'],
        pair_credit_yield=z*Nprod/o['A'],hot_absorbed_quantum_yield=Nprod/o['Ah'],
        free_energy_power=G,enthalpy_power=H,parasitic_heat=Ppar,hot_channel_heat=Qhot,
        resolved_hot_heat=resolved_heat,excitation_energies=energies,heat_out=Q,incident_energy=Ephot,exergy_destroyed=T0Sgen,eta=G/Ephot,
        robust_phi=[lo,hi],robust_eta=[lo*dg/Ephot,hi*dg/Ephot],
        optimized_g=max(sweep)[1],exact_arithmetic='fractions; all equality and inequality assertions passed')
    def conv(x):
        if isinstance(x,F): return {'exact':str(x),'decimal':float(x)}
        if isinstance(x,dict): return {k:conv(v) for k,v in x.items()}
        if isinstance(x,(list,tuple)): return [conv(v) for v in x]
        return x
    out=Path(__file__).resolve().parents[1]/'verification'/'benchmark.json'
    out.parent.mkdir(exist_ok=True); out.write_text(json.dumps(conv(result),indent=2)+'\n')
    print(json.dumps(conv({k:result[k] for k in ('product_rate','eta','robust_phi','robust_eta','optimized_g','heat_out','exergy_destroyed')}),indent=2))
if __name__=='__main__': main()
