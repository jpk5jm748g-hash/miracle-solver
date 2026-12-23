#!/usr/bin/env python3
"""V7 evidence extraction, interval model fit, spectral tail, and exact reduced design.
No DFT output is inferred from unfinished jobs. All new local arithmetic is Python.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json, re, zipfile, hashlib, math
from mpmath import iv
import numpy as np
from scipy.constants import h,k,c,e
from scipy.special import roots_legendre
ROOT=Path(__file__).resolve().parent
iv.dps=40
PI_L=F('3.14159265358979323846264338327950288'); PI_U=PI_L+F(1,10**35)
CP_L=PI_L*F('6.62607015e-34')*299792458/480
CP_U=PI_U*F('6.62607015e-34')*299792458/480

def parse_qe():
    path=ROOT/'github_solver/qe_run_46994103057.zip'
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest=='d5fc43c467e04d55407ed63879c71bae047c98c68cdba10562411ae2e5bd1520'
    rows=[]
    with zipfile.ZipFile(path) as z:
      for cut,mesh in [(100,10),(120,12)]:
        d=f'cut-{cut}-k-{mesh}/'; ph=z.read(d+'ph.out').decode(); scf=z.read(d+'scf.out').decode(); dyn=z.read(d+'dynmat.log').decode()
        assert all('JOB DONE.' in s for s in [ph,scf,dyn])
        eps=re.findall(r'Dielectric constant in cartesian axis\s+\(\s+([-\d.]+)',ph)[-1]
        rawsum=re.findall(r'Effective charges Sum: Mean:\s+([-\d.]+)',ph)[-1]
        zstar=re.findall(r'with asr applied:\s+atom\s+1\s+Si\s+Mean Z\*:\s+([-\d.]+)',ph)[-1]
        modes={int(i):f for i,f in re.findall(r'^\s*([1-6])\s+([-\d.]+)\s+[-\d.]+\s+[-\d.]+\s*$',dyn,re.M)}
        row=dict(cut_Ry=cut,mesh=mesh,eps_inf=eps,born_sum_raw=rawsum,zstar_asr=zstar,TO_ASR=modes[4],LO_ASR=modes[6],q={})
        for q in ['0.05','0.10']:
          s=z.read(d+'q-'+q+'.out').decode(); fs=re.findall(r'freq \(\s*\d+\)\s*=\s*[-\d.]+ \[THz\]\s*=\s*([-\d.]+) \[cm-1\]',s)
          ok='JOB DONE.' in s and len(fs)>=6 and len(z.read(d+'q-'+q+'.dyn'))>0
          row['q'][q]={'complete':ok,'cm_inv':fs[-6:] if ok else None}
        rows.append(row)
    cross=[]
    for cut,mesh,sha in [(100,12,'db114ec5e596bb0e25dfa5e9b5a1f9f72077426aef1314c3b5d0a49a0c891d16'),(120,10,'8bad78c4d1f940b72fdf20ff7a9e2c3e9bf1018d2b325e48a23b903089150bfc')]:
      file=ROOT/f'github_solver/qe_run_48909915435_{cut}_k{mesh}.zip'; assert hashlib.sha256(file.read_bytes()).hexdigest()==sha
      with zipfile.ZipFile(file) as z:
        d=f'cut-{cut}-k-{mesh}/';ph=z.read(d+'ph.out').decode();scf=z.read(d+'scf.out').decode();dyn=z.read(d+'dynmat.log').decode()
        assert all('JOB DONE.' in v for v in (ph,scf,dyn))
        eps=re.findall(r'Dielectric constant in cartesian axis\s+\(\s+([-\d.]+)',ph)[-1]
        modes={int(i):v for i,v in re.findall(r'^\s*([1-6])\s+([-\d.]+)\s+[-\d.]+\s+[-\d.]+\s*$',dyn,re.M)}
        cross.append(dict(cut_Ry=cut,mesh=mesh,eps_inf=eps,TO_ASR=modes[4],LO_ASR=modes[6],sha256=sha))
    return {'archive_sha256':digest,'run':46994103057,'status':'cancelled; complete outputs retained; 120 Ry q=0.10 incomplete','rows':rows,'independent_cross_checks':cross}


def I(x):return iv.mpf(str(x))
def ends(x):
    # Decimal strings are outward endpoints, not a binary64 rigor claim.
    return [iv.nstr(x.a,25),iv.nstr(x.b,25)]
def wide(v,half):return iv.mpf([str(F(v)-F(half)),str(F(v)+F(half))])
# mpmath iv cannot parse Fraction string with slash on all versions; use endpoints as exact decimal arithmetic
# For supplied displayed values use decimal addition in Python rational then exact quotient interval.
def rat(v):
    v=F(v); return iv.mpf(v.numerator)/v.denominator
def rounding(v,half):
    a,b=rat(F(v)-F(half)),rat(F(v)+F(half)); return iv.mpf([a.a,b.b])
def extract(x):return [float(x.a),float(x.b)] # display only; rigorous tests use interval endpoints directly

def fit(qe):
    row=qe['rows'][0]; f0=rounding(row['TO_ASR'],'0.005'); f1=rounding(row['q']['0.05']['cm_inv'][3],'0.0000005'); f2=rounding(row['q']['0.10']['cm_inv'][3],'0.0000005')
    u1=iv.sin(iv.pi*I('.05')/2)**2; u2=iv.sin(iv.pi*I('.10')/2)**2
    y1=f1*f1-f0*f0; y2=f2*f2-f0*f0
    B=(y2/u2-y1/u1)/(u2-u1); A=y1/u1-B*u1
    min_bound=f0*f0+A # A<0, B>0, u in [0,1]
    v2=A*(2*iv.pi*299792458*100)**2*(I('4.3596e-10')**2)/16
    assert A.b<0 and B.a>0 and min_bound.a>0
    # Stability bound is deliberately conservative, not a measured branch over the whole BZ.
    return {'model':'f_TO^2=f0^2+A u+B u^2, fcc invariant u in [0,1]','A_cm_inv_sq':extract(A),'B_cm_inv_sq':extract(B),'global_positive_floor_cm_inv_sq':extract(min_bound),'curvature_m2_s2':extract(v2),'rounding_only':True,'f0':row['TO_ASR'],'finite_q':row['q']}

def fermion():
    # Exact interval integration via monotonic factors (energies in eV).
    t=I('.1'); eV=I('1.602176634e-19'); hSI=I('6.62607015e-34'); kb=I('1.380649e-23')/eV
    N=2048; step=2*t/N
    def f(x,T):return 1/(1+iv.exp(x/(kb*T)))
    def tau(x,l):
      z=1-(x/(2*t))**2
      return 4*l*l*z/((1-l*l)**2+4*l*l*z)
    out=[]
    for lam in ['.4','.8','1']:
      l=I(lam); total=I(0)
      for j in range(N):
        a=j*step;b=(j+1)*step
        # use enclosing interval arithmetic; endpoint of band handled explicitly for lambda=1
        lo=I(1) if lam=='1' else (I(0) if j==N-1 else tau(b,l))
        hi=I(1) if lam=='1' else tau(a,l)
        dl=f(b,400)-f(a,300);du=f(a,400)-f(b,300)
        low=a*lo*iv.mpf([max(I(0).a,dl.a),max(I(0).a,dl.a)])
        up=b*hi*du
        total+=iv.mpf([max(I(0).a,low.a),up.b])*step
      val=2*eV*eV/hSI*total
      out.append({'lambda':lam,'heat_W_interval_display':extract(val)})
    mix=[(a+b)/2 for a,b in zip(out[0]['heat_W_interval_display'],out[1]['heat_W_interval_display'])]
    return {'N_positive_energy_cells':N,'t_eV':.1,'temperatures_K':[400,300],'results':out,'equal_sector_mixture_W_display':mix,'scope':'autonomous conserved-impurity electronic heat conductor; no particle current at common zero chemical potential'}

def spectral_tail(qe):
    row=qe['rows'][1]; ep=I(row['eps_inf']); TO=2*iv.pi*299792458*100*I(row['TO_ASR']); LO=2*iv.pi*299792458*100*I(row['LO_ASR']); gamma=I('9e11'); hbar=I('6.62607015e-34')/(2*iv.pi); E=I('1.602176634e-19')
    S=ep*(LO**2-TO**2); ws2=TO**2+S/(ep+1); B=2*S/(ep+1)**2; w0=I('.3')*E/hbar
    R=(ep-1)/(ep+1)+B/(w0*w0-ws2); Imax=B*gamma*w0/(w0*w0-ws2)**2
    assert R.b<1 and w0*w0-ws2>0
    out=[]
    for T in [400,1000]:
      a=hbar/(I('1.380649e-23')*T); t0=iv.exp(-a*w0)
      integ=hbar*t0*(w0/a+1/a**2)/(1-t0)
      bound=Imax**2*integ/(4*iv.pi**2*I('1e-8')**2*(1-R**2)**2)
      out.append({'Th_K':T,'above_0p3_eV_QS_p_upper_W_m2_display':float(bound.b)})
    return {'surface_energy_eV':extract(hbar*iv.sqrt(ws2)/E),'R_bound':extract(R),'imag_r_upper':extract(Imax),'bounds':out,'scope':'fixed Lorentz model, 10 nm, electrostatic p channel only; not full high frequency electronic absorption or propagating flux'}

def sqrt_bounds(v):
    # rational grid with spacing 1e-24, exact integer sqrt
    assert v>=0
    m=10**24; n=isqrt((v.numerator*m*m)//v.denominator)
    return F(n,m),F(n+1,m)

def geometry():
    # units SI except x in nm; uniform guided frame, four square columns.
    E=F('2e11'); kap=F(3); dt=F(100); w=F('1e-7'); A=F('1.285458e-10'); alpha=F('3e-6'); dc=F('1e-9'); db=F('1e-9'); dT=F('1e-9'); Lmin=F('2e-7'); sigma=F('5e8'); cap=F('.05'); D=F('4e11')*F('1e-6')**3/(12*(1-F('.2')**2)); s=F('8e-9')
    Ltherm=dT/(alpha*dt)
    def terms(x,cp,pi):
      X=x/F(10**9); L=900*X; pitch=L+2*w; force=cp*L**2/X**4
      comp=4*E*w*w*dc/force
      b0,b1=sqrt_bounds(pi*pi*E*w**4/(6*force))
      return (L,pitch,force,comp,b0,b1)
    def length_bounds(x):
      a=terms(x,CP_U,PI_L); b=terms(x,CP_L,PI_U)
      return min(a[3],a[4],Ltherm),min(b[3],b[5],Ltherm)
    a=terms(F(10),CP_U,PI_L); assert a[2]/(4*w*w)<sigma and 1-(a[0]/a[1])**2<cap
    assert length_bounds(F(10))[0]>Lmin
    bend=CP_U*900**4/(36*D)
    contraction=4*(bend+dc)/F('1e-8')
    assert bend<db and contraction<1
    # At a given x choose maximal feasible length and smallest width; proof in manuscript.
    def evaluate(x):
      L,P,fo,_,_,_=terms(x,CP_U,PI_L); l,r=length_bounds(x); optical=(L/P)**2*A/(x/F(10**9)+s)**2
      return optical-4*w*w*kap*dt/(l*P*P),optical-4*w*w*kap*dt/(r*P*P),l
    # Box bounds: active fraction increasing, gap flux decreasing, bypass decreasing (length and pitch increase).
    step=F(1,100); count=int((F(92)-10)/step); best=None; upper=None; bx=None; ul=None
    for j in range(count):
      l=10+j*step;r=l+step;m=(l+r)/2
      Lr,Pr,*_=terms(r,CP_U,PI_L); maxlen=length_bounds(r)[1]
      ub=(Lr/Pr)**2*A/(l/F(10**9)+s)**2-4*w*w*kap*dt/(maxlen*Pr**2)
      lb,_,_=evaluate(m)
      if best is None or lb>best: best,bx=lb,m
      if upper is None or ub>upper: upper,ul=ub,l
    assert upper>=best>0
    # Round length down to a whole nanometer, certify feasible explicit design.
    L,P,force,_,_,_=terms(bx,CP_U,PI_L); length=F(int(length_bounds(bx)[0]*10**9),10**9)
    opt=(L/P)**2*A/(bx/F(10**9)+s)**2; leak=4*w*w*kap*dt/(length*P**2)
    stress=force/(4*w*w); buck=PI_L**2*E*w**4/(12*length**2); compression=force*length/(4*E*w*w)
    assert length>=Lmin and stress<sigma and buck>=force/2 and compression<=dc and alpha*dt*length<=dT
    return {'model_scope':'guided rigid frame, simply supported plate, local QS p-flux and stipulated ideal pressure, constant property columns; not FEM or fabricated device','global_score_lower_exact':str(best),'global_score_upper_exact':str(upper),'global_score_W_m2':[float(best),float(upper)],'cells':count,'cell_width_nm':float(step),'best_tested_min_gap_nm':float(bx),'nominal_gap_nm':float(bx+4),'upper_cell_left_nm':float(ul),'plate_side_um':float(L*10**6),'pitch_um':float(P*10**6),'post_count':4,'post_width_nm':100,'post_length_nm':float(length*10**9),'projected_frame_fraction':float(1-(L/P)**2),'optical_flux_lower_W_m2':float(opt),'post_heat_leak_W_m2':float(leak),'feasible_score_W_m2':float(opt-leak),'post_stress_upper_MPa':float(stress/10**6),'buckling_factor_lower':float(4*buck/force),'compression_upper_nm':float(compression*10**9),'thermal_drift_nm':float(alpha*dt*length*10**9),'plate_bending_upper_nm':float(bend*10**9),'contraction_upper':float(contraction),'conductivity_W_mK':3,'E_GPa':200,'stress_allowance_MPa':500}

def main():
    qe=parse_qe(); out=dict(qe=qe,nonlocal_fit=fit(qe),autonomous_fermion=fermion(),spectral_tail=spectral_tail(qe),recessed_posts=geometry())
    (ROOT/'v7_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
