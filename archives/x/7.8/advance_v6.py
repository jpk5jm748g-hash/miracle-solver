#!/usr/bin/env python3
"""V6: exact interacting collision current, rational robust geometry, QE evidence parser.
Exact arithmetic is used for the stationary cycle and design enclosure. DFPT data
are solver outputs (not certified exact continuum values). All local fluxes are
for a rounded, fixed Lorentz model with stipulated damping.
"""
from pathlib import Path
from fractions import Fraction as F
from math import prod, log, sqrt, pi
import re, json, csv, zipfile, sys, hashlib
import numpy as np
from scipy.constants import h, k, c, elementary_charge as e, epsilon_0, atomic_mass
from scipy.special import roots_legendre
ROOT=Path(__file__).resolve().parent

def ring():
    # In order: 00, 01, 11, 10; cold, hot, cold, hot edges.
    a=[F(1,17),F(1,65),F(256,257),F(8,9)]
    b=[1-q for q in a]
    coeff=[F(0),F(0)]; trees=[F(0)]*4
    for root in range(4):
      for removed in range(4):
        val=F(1);hot=0
        for i in range(4):
          if i==root: continue
          j=i
          while j not in (root,removed): j=(j+1)%4
          edge=i if j==root else (i-1)%4
          val*=a[edge] if j==root else b[edge]; hot+=edge%2
        coeff[hot-1]+=val; trees[root]+=val
    p=[q/sum(trees) for q in trees]
    J=(prod(a)-prod(b))/sum(trees)
    assert sum(p)==1 and all(p[i]*a[i]-p[(i+1)%4]*b[i]==J for i in range(4))
    assert prod(a)==2*prod(b) and coeff[0]==coeff[1]
    assert J==F(512,2542425)
    U=k*1200*log(2); r=1e12
    return dict(forward=[str(x) for x in a],reverse=[str(x) for x in b],stationary=[str(x) for x in p],tree_coefficients=[str(x) for x in coeff],cycle_rate_per_equal_contact_rate=str(J),affinity='ln(2)',interaction_eV=U/e,contact_rate_each_s_inv=r,heat_W=U*float(J)*r,entropy_W_K=U*float(J)*r*(1/300-1/400),optimum_rate_fraction_hot='1/2',scope='exact diagonal collision dynamics; fresh Gibbs qubits, no weak-coupling approximation; not autonomous continuous-reservoir NESS')

# Use explicit rational enclosure of pi. All other geometry inputs are defined decimals.
piL=F('3.14159265358979323846264338327950288'); piU=piL+F(1,10**35)
CpL=piL*F('6.62607015e-34')*299792458/480; CpU=piU*F('6.62607015e-34')*299792458/480
BL= CpL*10**36/F(50000000); BU=CpU*10**36/F(50000000)
A=F('1.285458e8'); bypass=F(10**9); cap=F('0.05')

def bisect_root(B,delta):
    cc=2*delta
    def sign(x):return -2*A*x**5+A*B*(2*x+4*cc)+4*bypass*B*(x+cc)**3
    l,r=F(10),F(100)-cc
    assert sign(l)>0 and sign(r)<0
    for _ in range(65):
      m=(l+r)/2
      if sign(m)>0:l=m
      else:r=m
    return l,r

def phistress(x,B):return B/(x**4+B)
def score(x,cc,phi):return (1-phi)*A/(x+cc)**2-bypass*phi

def plain_design(delta):
    l=bisect_root(BL,delta)[0]; r=bisect_root(BU,delta)[1];cc=2*delta
    pmin=phistress(r,BL);pmax=phistress(l,BU)
    lo=(1-pmax)*A/(r+cc)**2-bypass*pmax;hi=(1-pmin)*A/(l+cc)**2-bypass*pmin
    assert pmax<cap and l>=10 and r+cc<=100
    return dict(delta_nm=float(delta),nominal_gap_nm=[float(l+delta),float(r+delta)],score_W_m2=[float(lo),float(hi)],support=[float(pmin),float(pmax)],root_exact_bounds=[str(l+delta),str(r+delta)],score_exact_bounds=[str(lo),str(hi)])

def rail_design(delta=F(2), wmin=F(20), alpha=F(900)):
    # alpha=L/x, x actual minimum gap. plate thickness=1 um; deflection <=1 nm.
    D=F(400*10**9)*F('1e-6')**3/(12*(1-F('0.2')**2))
    db=F('1e-9'); assert CpU*alpha**4/(36*D)<db
    assert 4*CpU*alpha**4/(36*D*F('1e-8'))<1
    kk=wmin/alpha; cc=2*delta
    def rail(x):return 1-(x/(x+kk))**2
    def fill(x,B):return max(rail(x),phistress(x,B))
    # All x in [10,100-2delta] feasible for given phi cap.
    assert fill(F(10),BU)<cap
    # rational whole-domain branch enclosure: decreasing fill; decreasing optical coefficient.
    # 0.001 nm exact partition. Lower via feasible center with worst pressure coefficient.
    step=F(1,1000); n=int((F(100)-cc-10)/step)
    best=None; upper=None; best_x=None; upper_x=None
    for i in range(n):
      l=10+i*step; r=l+step; m=(l+r)/2
      lb=score(m,cc,fill(m,BU)); pmin=fill(r,BL)
      ub=(1-pmin)*A/(l+cc)**2-bypass*pmin
      if best is None or lb>best:best,best_x=lb,m
      if upper is None or ub>upper:upper,upper_x=ub,l
    assert best<=upper
    return dict(delta_nm=float(delta),wmin_nm=float(wmin),alpha=float(alpha),cells=n,score_W_m2=[float(best),float(upper)],score_exact_bounds=[str(best),str(upper)],candidate_nominal_gap_nm=float(best_x+delta),upper_cell_nominal_nm=[float(upper_x+delta),float(upper_x+step+delta)],candidate_tile_clear_width_um=float(alpha*best_x/1000),candidate_fill=float(fill(best_x,BU)),candidate_active_W_m2=float((1-fill(best_x,BU))*A/(best_x+cc)**2),candidate_bypass_W_m2=float(bypass*fill(best_x,BU)),plate_deflection_bound_nm=float(CpU*alpha**4/(36*D)*10**9),contraction_bound=float(4*CpU*alpha**4/(36*D*F('1e-8'))),scope='local pressure, simply supported thin square plate, rail footprint and reduced heat score; no actual SiC force, rail material identification, or nonlocal roughness solution')

def rail_threshold():
    # In this example the minimum rail width dominates stress at every feasible x.
    x=F(10);kk=F(20,900);ss=F(4);phi=1-(x/(x+kk))**2
    assert 2*kk*x**3+kk**2*x**2>BU and x*x>ss*x+ss*kk
    bcrit=(1-phi)*A/(phi*(x+ss)**2); kap=bcrit*F('1e-7')/100
    j=(1-phi)*A/(x+ss)**2-F('1e8')*phi
    assert j>0
    return dict(critical_kappa_W_mK=float(kap),critical_kappa_exact=str(kap),positive_example_kappa_W_mK=.1,positive_example_score_W_m2=float(j),positive_example_nominal_gap_nm=12,positive_example_tile_um=9,positive_example_fill=float(phi))

def read_qe():
    rows=[]
    for zpath in sorted((ROOT/'github_solver').glob('qe_run_*.zip')):
      with zipfile.ZipFile(zpath) as z:
        for name in z.namelist():
          if not re.match(r'cut-\d+-k-\d+/ph\.out$',name):continue
          pth=name.rsplit('/',1)[0]; scf=z.read(pth+'/scf.out').decode(); ph=z.read(name).decode()
          if 'JOB DONE.' not in scf or 'JOB DONE.' not in ph:continue
          cut,mesh=map(int,re.findall(r'\d+',pth)); eps=float(re.findall(r'Dielectric constant in cartesian axis\s+\(\s+([-\d.]+)',ph)[-1]);
          freqs=[float(v) for v in re.findall(r'freq \(\s*\d+\)\s*=\s*[-\d.]+ \[THz\]\s*=\s*([-\d.]+) \[cm-1\]',ph)][-6:]
          # Raw charge sum and the explicitly ASR-projected reported charge.
          zstar=float(re.findall(r'with asr applied:\s+atom\s+1\s+Si\s+Mean Z\*:\s+([-\d.]+)',ph)[-1]); rawsum=float(re.findall(r'Effective charges Sum: Mean:\s+([-\d.]+)',ph)[-1]);
          energy=float(re.findall(r'!\s+total energy\s+=\s+([-\d.]+) Ry',scf)[-1]);
          row=dict(run=zpath.stem,cut_Ry=cut,k_mesh=mesh,eps_inf=eps,zstar_asr=zstar,raw_born_sum=rawsum,raw_acoustic_cm_inv=freqs[0],raw_TO_cm_inv=freqs[3],energy_Ry=energy,scf_complete=True,dfpt_complete=True)
          for q in ('0.05','0.10'):
            fn=f'{pth}/q-{q}.out'
            if fn in z.namelist():
              txt=z.read(fn).decode();fs=[float(v) for v in re.findall(r'freq \(\s*\d+\)\s*=\s*[-\d.]+ \[THz\]\s*=\s*([-\d.]+) \[cm-1\]',txt)][-6:];
              if 'JOB DONE.' in txt and len(fs)==6:row['q_'+q+'_cm_inv']=fs
          if pth+'/dynmat.log' in z.namelist():
            logtxt=z.read(pth+'/dynmat.log').decode();row['dynmat_log_tail']=logtxt[-2500:]
          # Long-wavelength model: use raw optical triplet and charge ASR for an illustrative local fit.
          mu=28.085*12.011/(28.085+12.011)*atomic_mass; V=(4.3596e-10)**3/4
          S=(zstar*e)**2/(epsilon_0*V*mu); omto=2*pi*c*100*freqs[3]; omlo=sqrt(omto**2+S/eps); oms=sqrt(omto**2+S/(eps+1))
          row.update(oscillator_strength_rad2_s2=S,derived_LO_cm_inv=omlo/(2*pi*c*100),derived_surface_cm_inv=oms/(2*pi*c*100),derived_static_eps=eps+S/omto**2)
          rows.append(row)
    return sorted(rows,key=lambda x:x['cut_Ry'])

def qs_float(row,n):
    # finite rectangle with high-order quadrature; compare refinements, not error certificate.
    Th,Tc=400.,300.; Om=1e14; gamma=.009
    tt=(2*pi*c*100*row['raw_TO_cm_inv']/Om)**2; S=row['oscillator_strength_rad2_s2']/Om**2; ep=row['eps_inf'];
    cuts=[0,1.4,1.92,4,20]; xs=[]; wx=[]
    def nodes(N,a,b):q,w=roots_legendre(N);return a+(q+1)*(b-a)/2,w*(b-a)/2
    for a,b in zip(cuts[:-1],cuts[1:]):
      x,w=nodes(n,a,b);xs.extend(x);wx.extend(w)
    x=np.array(xs);wx=np.array(wx);y,wy=nodes(n,0,24)
    eps=ep+S/(tt-x*x-1j*gamma*x); r=(eps-1)/(eps+1); u=np.exp(-2*y); tau=4*r[:,None].imag**2*u/abs(1-r[:,None]**2*u)**2
    assert np.max(tau)<1+1e-10
    E=h/(2*pi)*Om*x; W=E*(1/np.expm1(E/(k*Th))-1/np.expm1(E/(k*Tc)))
    return float(Om/(4*pi*pi*1e-16)*np.dot(wx*W,tau@(y*wy)))

def main():
    rows=read_qe()
    for row in rows:
      a=qs_float(row,192);b=qs_float(row,384);row.update(qs_10nm_W_m2=b,qs_refinement_relative=abs(a-b)/b)
    result=dict(ring=ring(),plain_design=[plain_design(F(s)) for s in ('0','0.5','1','2','5')],rail_design=rail_design(),rail_threshold=rail_threshold(),qe=rows)
    (ROOT/'v6_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
