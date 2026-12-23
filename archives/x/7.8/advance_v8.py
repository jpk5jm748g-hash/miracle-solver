#!/usr/bin/env python3
"""New V8 evidence and local arithmetic. Run after retaining raw QE ZIPs.
Rational mechanical bounds and outward mpmath interpolation; ED is a numerical diagnostic.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import hashlib, json, re, zipfile
import numpy as np
from mpmath import iv
import advance_v7 as v7
ROOT=Path(__file__).resolve().parent
iv.dps=45

def qe():
    f=ROOT/'github_solver/qe_run_48909915435_120_k12_q010.zip'
    sha=hashlib.sha256(f.read_bytes()).hexdigest()
    assert sha=='ef2f8060e2e8c695da1683a00dbaeded126bb9f05b0633de4829a08d83a056c7'
    d='cut-120-k-12/'
    with zipfile.ZipFile(f) as z:
        assert all('JOB DONE.' in z.read(d+i).decode() for i in ['scf.out','ph.out','dynmat.log','q-0.10.out'])
        assert len(z.read(d+'q-0.10.dyn'))>0
        fs=re.findall(r'freq \(\s*\d+\)\s*=\s*[-\d.]+ \[THz\]\s*=\s*([-\d.]+) \[cm-1\]',z.read(d+'q-0.10.out').decode())[-6:]
        assert len(fs)==6
        dyn=z.read(d+'dynmat.log').decode()
        modes={int(i):v for i,v in re.findall(r'^\s*([1-6])\s+([-\d.]+)\s+[-\d.]+\s+[-\d.]+\s*$',dyn,re.M)}
        ph=z.read(d+'ph.out').decode()
        eps=re.findall(r'Dielectric constant in cartesian axis\s+\(\s+([-\d.]+)',ph)[-1]
    old=v7.parse_qe()['rows'][1]; assert old['eps_inf']==eps
    assert old['TO_ASR']==modes[4] and old['LO_ASR']==modes[6]
    old['q']['0.10']={'complete':True,'cm_inv':fs}
    out={'sha256':sha,'artifact_id':16588274371,'run':48909915435,'commit':'238064a794227d3ba06ddf04e7cb27bbd623d91f','row':old,'interpolants':{}}
    for label,i in [('TO',3),('LO',5)]:
        f0=v7.rounding(old[label+'_ASR'],'0.005'); f1=v7.rounding(old['q']['0.05']['cm_inv'][i],'0.0000005'); f2=v7.rounding(fs[i],'0.0000005')
        u1=iv.sin(iv.pi*iv.mpf('.05')/2)**2;u2=iv.sin(iv.pi*iv.mpf('.10')/2)**2
        y1=f1**2-f0**2;y2=f2**2-f0**2
        B=(y2/u2-y1/u1)/(u2-u1);A=y1/u1-B*u1
        # lower polynomial envelope over [0,1], using interval endpoint bounds and vertex test
        assert A.b<0
        if B.a>0 and (-A.a/(2*B.a)).b<1:
            floor=f0.a**2-A.a**2/(4*B.a)
        else:
            floor=f0.a**2+A.a+min(iv.mpf(0),B.a)
        assert floor.a>0
        # conservative direct bound for report as well
        out['interpolants'][label]={'A':v7.extract(A),'B':v7.extract(B),'min_squared_cm_inv_lower':float(floor.a),'curvature_m2_s2':v7.extract(A*(2*iv.pi*299792458*100)**2*iv.mpf('4.3596e-10')**2/16),'rounding_only':True,'at_u1':v7.extract(f0**2+A+B)}
    # Independent extrapolants invert LO and TO at u=1; construct a positive joint interpolation instead.
    assert out['interpolants']['LO']['at_u1'][1] < out['interpolants']['TO']['at_u1'][0]
    T0=v7.rounding(old['TO_ASR'],'0.005'); L0=v7.rounding(old['LO_ASR'],'0.005')
    samples=[(T0,L0)]+[(v7.rounding(old['q'][q]['cm_inv'][3],'0.0000005'),v7.rounding(old['q'][q]['cm_inv'][5],'0.0000005')) for q in ['0.05','0.10']]
    Ts=[T*T for T,L in samples]; spl=[L*L-T*T for T,L in samples];assert all(x.a>0 for x in spl)
    out['joint_positive_interpolant']={'formula':'T^2=sum w_j*T_j^2, L^2=T^2+sum w_j*(L_j^2-T_j^2), w_j=ell_j^2/sum ell_i^2','TO_squared_envelope': [min(float(x.a) for x in Ts), max(float(x.b) for x in Ts)],'positive_splitting_squared_envelope':[min(float(x.a) for x in spl),max(float(x.b) for x in spl)],'rounding_only':True,'note':'Scalar fcc periodic interpolant, not a full tensor or surface response. No derivative at Gamma inferred from this joint interpolation.'}
    # finite slope (not q->0 limit): frequency*2pi / physical wavevector
    out['acoustic_finite_phase_velocities_m_s']={q:[float((iv.mpf(s)*100*299792458*iv.mpf('4.3596e-10')/iv.mpf(q)).mid) for s in row['cm_inv'][:3]] for q,row in old['q'].items()}
    return out

# Physical constants conservatively rounded as exact fractions; the pressure law is a stipulated model.
CP_L,CP_U=v7.CP_L,v7.CP_U
EP_L=F('8.8541878127e-12');EP_U=F('8.8541878230e-12') # envelope of chosen vacuum permittivity constants

def geometry():
    # Four square columns, a simply-supported plate, equal-vacuum chambers with bounded external imbalance.
    # Model includes an additional uniform voltage and pressure, not actual Lifshitz forces or 3D contacts.
    E=F('2e11');kap=F(3);dt=F(100);w=F('1e-7');A=F('1.285458e-10');alpha=F('3e-6')
    dc=F('1e-9'); db=F('1e-9'); dT=F('1e-9'); lmin=F('2e-7'); sigma=F('5e8'); cap=F('.05')
    D=F('4e11')*F('1e-6')**3/(12*(1-F('.2')**2));s=F('8e-9');p0=F(10000);V=F('.2'); aspect=800
    th=dT/(alpha*dt)
    def bounds(x,y):
        X=x/F(10**9);Y=y/F(10**9);La=aspect*X;Lb=aspect*Y;Pa=La+2*w;Pb=Lb+2*w
        # exact extrema via monotone factors; p decreases while area increases.
        pl=CP_L/Y**4+EP_L*V**2/(2*Y**2)+p0
        pu=CP_U/X**4+EP_U*V**2/(2*X**2)+p0
        fl=pl*La**2;fu=pu*Lb**2
        # upper/lower lengths for compliance, thermal drift, Euler safety factor >=2
        b0,_=v7.sqrt_bounds(v7.PI_L**2*E*w**4/(6*fu));_,b1=v7.sqrt_bounds(v7.PI_U**2*E*w**4/(6*fl))
        ll=min(4*E*w*w*dc/fu,b0,th);lu=min(4*E*w*w*dc/fl,b1,th)
        bl=pl*La**4/(36*D);bu=pu*Lb**4/(36*D)
        # derivative of the stipulated pressure: -4 C/d^5 - eps0 V^2/d^3.
        deru=4*CP_U/X**5+EP_U*V**2/X**3
        contraction=deru*(Lb**4/(36*D)+lu*Lb**2/(4*E*w*w))
        optical_l=(La/Pa)**2*A/(Y+s)**2;optical_u=(Lb/Pb)**2*A/(X+s)**2
        heat_l=4*w*w*kap*dt/(lu*Pb**2);heat_u=4*w*w*kap*dt/(ll*Pa**2)
        return locals()
    def feasible(x):
        b=bounds(x,x)
        # Re-evaluate exact chosen length, rounded DOWN to whole nm.
        length=F(int(b['ll']*10**9),10**9)
        comp=b['fu']*length/(4*E*w*w); buck=v7.PI_L**2*E*w**4/(12*length**2)
        contr=b['deru']*(b['Lb']**4/(36*D)+length*b['Lb']**2/(4*E*w*w))
        if not (length>=lmin and b['bu']<=db and b['fu']/(4*w*w)<=sigma and 1-(b['La']/b['Pa'])**2<=cap and buck>=b['fu']/2 and comp<=dc and alpha*dt*length<=dT and contr<1):return None
        leak=4*w*w*kap*dt/(length*b['Pa']**2);score=b['optical_l']-leak
        return dict(score=score,x=x,nominal=x+4,length=length,plate=b['La'],pitch=b['Pa'],pressure=b['pu'],compression=comp,buckling=4*buck/b['fu'],bend=b['bu'],contr=contr,stress=b['fu']/(4*w*w),optical=b['optical_l'],leak=leak,thermal=alpha*dt*length)
    # model design space 10..40 nm; upper bounds include potentially infeasible boxes, safe but conservative.
    step=F(1,100); N=3000;best=None;ub=None;ubx=None;boxes=0
    for j in range(N):
        a=F(10)+j*step;b=a+step;v=bounds(a,b)
        if v['bl']>db or v['lu']<lmin or v['fl']/(4*w*w)>sigma or 1-(v['Lb']/v['Pb'])**2>cap:continue
        # Maximum possible radiative-minus-bypass objective in each box.
        u=v['optical_u']-v['heat_l'];boxes+=1
        if ub is None or u>ub:ub,ubx=u,a
        q=feasible((a+b)/2)
        if q and (best is None or q['score']>best['score']):best=q
    assert best and ub>=best['score']>0
    return dict(scope='Stipulated pressure envelope C/d^4+eps0 V^2/(2d^2)+p0, linear axial columns and simply supported plate. Not actual nonequilibrium Lifshitz pressure, full frame or manufacturable device.',p0_Pa=10000,Vpatch_max_V=.2,aspect=aspect,space_nm=[10,40],cells=N,non_pruned=boxes,upper_cell_nm=float(ubx),score_interval_W_m2=[float(best['score']),float(ub)],score_exact=[str(best['score']),str(ub)],best={k:float(v) for k,v in best.items()},best_exact={k:str(v) for k,v in best.items()})

def spin_diagnostic():
    # Finite dimensionless XXZ chain; interacting baths and links, no collision resets.
    # Exact diagonalization in floating point, not thermodynamic-limit numerical proof.
    from scipy.linalg import eigh
    X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1.,-1.]);I=np.eye(2)
    n=5;dim=2**n
    def op(j,A):
        r=np.array([[1.]],complex)
        for i in range(n):r=np.kron(r,A if i==j else I)
        return r
    def link(j):return .4*(op(j,X)@op(j+1,X)+op(j,Y)@op(j+1,Y))+.7*op(j,Z)@op(j+1,Z)
    HL=link(0)+.23*(op(0,Z)+op(1,Z));HR=link(3)+.23*(op(3,Z)+op(4,Z));HC=.31*op(2,Z);V=link(1)+link(2);H=HL+HR+HC+V
    def gibbs(H,beta):
        e,u=eigh(H);p=np.exp(-beta*(e-e.min()));return (u*(p/p.sum()))@u.conj().T
    # use subsystem extraction from isolated dimension matrices
    hl=.4*(np.kron(X,X)+np.kron(Y,Y))+.7*np.kron(Z,Z)+.23*(np.kron(Z,I)+np.kron(I,Z))
    rho=np.kron(np.kron(gibbs(hl,.5),np.eye(2)/2),gibbs(hl,1.));eig,vec=eigh(H);rhoH=vec.conj().T@rho@vec
    def exp(A,r):return float(np.trace(A@r).real)
    def entropy(r):
        a=np.linalg.eigvalsh(r);a=a[a>0];return float(-a@np.log(a))
    def central(r):return np.einsum('abcaec->be',r.reshape(4,2,4,4,2,4))
    rows=[]
    for t in [0,.1,.5,1.,2.,5.,10.]:
        phase=np.exp(-1j*eig*t);rt=vec@(phase[:,None]*rhoH*phase.conj()[None,:])@vec.conj().T
        Qh=exp(HL,rho)-exp(HL,rt);Qc=exp(HR,rho)-exp(HR,rt);dS=entropy(central(rt))-np.log(2);sig=dS-.5*Qh-Qc
        err=Qh+Qc-(exp(HC+V,rt)-exp(HC+V,rho))
        assert sig>=-1e-12 and abs(err)<1e-11 and abs(np.trace(rt)-1)<1e-11
        rows.append(dict(time=t,Qh=Qh,Qc=Qc,sigma=sig,energy_balance_residual=err))
    return dict(scope='finite 5-spin XXZ diagnostic; floating point only, no infinite-time proof from this run',rows=rows)

if __name__=='__main__':
    out=dict(qe=qe(),robust_support=geometry(),interacting_spin_diagnostic=spin_diagnostic())
    (ROOT/'v8_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
