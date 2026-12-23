"""R09: exact joint aligned-chain Bernstein certificate, finite spectral reservoir
and capacity-density enclosure; nominal circuit design arithmetic separately labeled."""
import sympy as s, numpy as np, time, json
from pathlib import Path
from fractions import Fraction as F
from math import pi, sqrt, ceil
ROOT=Path(__file__).resolve().parent
from math import comb
R=s.Rational
U,V,A,B=s.symbols('U V A B',real=True)
cap=[R('640.003'),R('640.70732'),R(900000),R(900000)]
# rectangular necessary conditions from cut inequalities; conservative rational rounding
lo=[R(428),R(428),R(289000),R(289000)]
e=R('.99540756525')
L=lambda v,b:1+1/v+(v+1)**2/(b*v)
u=e*L(cap[1],cap[3])/(1-e*L(cap[1],cap[3]));v=e*L(cap[0],cap[2])/(1-e*L(cap[0],cap[2]));a=(u+2)/(cap[1]/(1+cap[1])/e-1-1/cap[0]);b=(v+2)/(cap[0]/(1+cap[0])/e-1-1/cap[1]);assert all(x>=y for x,y in zip([u,v,a,b],lo))
# all rates MHz
h=R('.005');ue=U*R('.001');vo=V*R('.1');X=A*R('.001')*R('.0001')/4;Y=B*R('.1')*R('.0001')/4
p=(ue+R('.001'))/2-s.I*h;q=(vo+R('.1'))/2-s.I*h;r=R('.00005')-s.I*h
D=p*q*r+X*q+Y*p
poly=s.Poly(s.expand(e*D*s.conjugate(D)-ue*vo*X*Y),U,V,A,B)
# convert via power basis on unit square then tensor Bernstein degree 2
zz=[U,V,A,B]
P=s.Poly(poly.as_expr().subs(dict(zip(zz,[l+(c-l)*z for l,c,z in zip(lo,cap,zz)])),simultaneous=True),*zz)
inds=list(np.ndindex((3,)*4));coeff=np.empty((3,)*4,dtype=object)
for idx in inds:
 coeff[idx]=sum(P.coeff_monomial(j)*s.prod(R(comb(i,k),comb(2,k)) for i,k in zip(idx,j)) for j in inds if all(k<=i for k,i in zip(j,idx)))
den=s.ilcm(*[x.q for x in coeff.flat]);coeff=np.array([int(x*den) for x in coeff.flat],dtype=object).reshape((3,)*4)
def split(c,ax):
 c=np.moveaxis(c,ax,0);a,b,d=c;mid=a+2*b+d
 return [np.moveaxis(np.stack([4*a,2*(a+b),mid]),0,ax),np.moveaxis(np.stack([mid,2*(b+d),4*d]),0,ax)]
stack=[(coeff,0)];n=0;depth=0;start=time.monotonic()
while stack:
 c,d=stack.pop();n+=1;depth=max(depth,d)
 if min(c.flat)>=0:continue
 # use max absolute adjacent differences normalized automatically; monotonic variation axis selection; choose cycling for determinism
 if max(c.flat)<0:raise RuntimeError('negative box')
 if d>160 or n>2000000:raise RuntimeError(('limit',n,d))
 ax=max(range(4),key=lambda i:max(abs(x) for x in np.diff(c,axis=i).flat))
 for q in split(c,ax):stack.append((q,d+1))
 if n%100000==0:print(n,d,len(stack),time.monotonic()-start,flush=True)
print('PASS joint Bernstein certificate:',n,depth)
assert not stack
result={'joint_aligned_chain':{'upper_exact':str(e),'lower_exact':json.loads((ROOT/'results_r02.json').read_text())['global_band_external_loading']['eta_lower_exact'],'visited_boxes':n,'max_depth':depth,'scope':'zero relative detunings; three scalar modes; fixed internal floors; variable four positive caps'}}
# Positive-frequency continuum (MHz-normalized, common carrier 5000 MHz).
# Tail self-energy: bound pi from below by 3, symmetric omitted wings.
H=F(1,200);Lcut=F(1000);k=[F('.001'),F('.1'),F('.0001')];width=[F(10),F(100),F(1)];ports=[F('.640003'),F('64.070732'),F(0)]
eps=[];tails=[]
for kj,bj,pj in zip(k,width,ports):
    a=bj/2;l2=kj*bj/4
    tail=2*l2*a*H/(9*Lcut**3*(1-(H/Lcut)**2))
    linewidth=pj+kj*a*a/(a*a+H*H)
    tails.append(tail);eps.append(tail/linewidth)
epsmax=max(eps);amp=4*epsmax;power=2*amp
assert amp<F('9e-12')
result['positive_frequency_reservoir']={'cutoff_halfwidth_MHz':1000,'carrier_min_MHz':5000,'diagonal_selfenergy_tail_MHz':[float(x) for x in tails],'weighted_relative_error_exact':str(epsmax),'amplitude_error_upper':float(amp),'efficiency_error_upper':float(power),'eta_band_lower':float(F('.9954077868')-power),'output_noise_difference_upper_cold':float(2*F('6.2e-6')*amp),'scope':'passive stationary on-band rotating-wave model; only internal baths replaced; selected external Markov ports retained'}
# Capacity-density integral for R02 passive zero-detuning chain, normalized MHz.
x=s.symbols('x',real=True);u,v=R('.640003'),R('64.070732');X,Y=R('.0225'),R('2.25');a=(u+R('.001'))/2;b=(v+R('.1'))/2;c=R('.00005')
D=(a-s.I*x)*(b-s.I*x)*(c-s.I*x)+X*(b-s.I*x)+Y*(a-s.I*x)
P=s.Poly(s.expand(D*s.conjugate(D)),x);assert all(P.nth(j)>0 for j in (0,2,4,6)) and all(P.nth(j)==0 for j in (1,3,5))
pc=[F(P.nth(j)) for j in (0,2,4,6)];N=F(u*v*X*Y)
assert pc[0]>N
# Certified fixed-point log enclosure from exact rational atanh series, each term rounded down.
SCALE=10**27;TERMS=24
def unit_log(q):
    assert 1<=q<=2
    z=(q-1)/(q+1);a,b=z.numerator,z.denominator
    a2,b2=a*a,b*b;ap,bp=a,b;total=0
    for j in range(TERMS):
        total+=(2*SCALE*ap)//((2*j+1)*bp);ap*=a2;bp*=b2
    tail=F(2*ap*b2,(2*TERMS+1)*bp*(b2-a2));upper=total+TERMS+ceil(SCALE*tail)
    return F(total,SCALE),F(upper,SCALE)
L2=unit_log(F(2))
def log2(q):
    k=0
    while q<1:q*=2;k-=1
    while q>2:q/=2;k+=1
    a,b=unit_log(q)
    return k+a/L2[1],k+b/L2[0]
def entropy(q):
    a,b=log2(1+q);c,d=log2(q)
    return (1+q)*a-q*d,(1+q)*b-q*c
nb=F('6.2e-6');glo,ghi=entropy(nb)
def cap_at(x):
    z=x*x;d=sum(p*z**i for i,p in enumerate(pc));ratio=N/(d-N)
    return (F(0),F(0)) if ratio<=1 else log2(ratio)
# Even, decreasing density; exact rectangles enclose integral, no tail past 0.154 MHz.
step=F(1,50000);end=F('.154');M=int(end/step);assert M*step==end
assert cap_at(end)==(0,0)
prev=cap_at(F(0));vlo=vhi=tlo=F(0)
for j in range(1,M+1):
    cur=cap_at(j*step);vlo+=cur[0];vhi+=prev[1];tlo+=max(F(0),cur[0]-ghi);prev=cur
scale=2*step*10**6
result['finite_window_capacity_density']={'vacuum_lower_qubits_per_s':int(scale*vlo),'vacuum_upper_qubits_per_s':ceil(scale*vhi),'cold_thermal_lower_qubits_per_s':int(scale*tlo),'cold_thermal_upper_qubits_per_s':ceil(scale*vhi),'bath_occupation_upper':float(nb),'grid_cells_per_half_axis':M,'grid_step_MHz':float(step),'support_cutoff_MHz':float(end),'scope':'R02 fixed passive effective model; asymptotic unrestricted-energy capacity per window duration for independent repetitions of full window channels; not physical bit rate or nonlinear channel'}
# Engineering dimensions: ideal series capacitors / vacuum gap with no fringing.
hp=6.62607015e-34;kb=1.380649e-23;c0=299792458.;epsilon0=8.8541878128e-12
r02=json.loads((ROOT/'results_r02.json').read_text())['AlN_1D_reference'];Cp=r02['Cp_F'];ref=r02['projected_bare_G_Hz'];ratio=150000/ref
Cb=ratio*Cp;Cg=2*Cb/(1-ratio);Ct=1/(50*2*pi*5e9);Cs=Ct-Cb;gap=100e-9;area=Cg*gap/epsilon0
Q=c0/1.55e-6/1e5;ng=4;alpha=2*pi*ng/(1.55e-6*Q)
Te=.0200119093268;Tm=.1000719907956;Tb=.02;Pe=3e-15;Ge=1e-9
photonic=pi*pi*kb*kb/(6*hp)*(Tm*Tm-Te*Te);margin=Ge*(Te-Tb)-Pe-photonic
assert margin>0
result['capacitive_isolation_candidate']={'projected_participation_ratio':ratio,'effective_series_branch_F':Cb,'each_vacuum_gap_capacitance_F':Cg,'cold_shunt_F':Cs,'vacuum_gap_m':gap,'ideal_parallel_plate_area_m2':area,'ideal_square_side_m':sqrt(area),'plate_fringe_warning':True,'optical_internal_Q_target':Q,'assigned_group_index':ng,'max_total_power_attenuation_per_m':alpha,'max_equivalent_dB_per_cm':alpha*10/np.log(10)/100,'one_ideal_differential_heat_channel_W':photonic,'cold_remaining_heat_budget_W':margin,'scope':'lumped electrostatic participation and ideal one-channel heat ceiling only; actual pads, stray modes, material and full overlap require field certification'}
(ROOT/'results_r09.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
# Retune the ideal 1D plate at zero canonical LC charge (not the coupled hybrid eigenvalues).
from math import atan, sin
from scipy.optimize import brentq
rho=3260.;cE=395e9;piezo=1.55;eps=9.5*epsilon0;alpha_p=piezo/eps;cD=cE+piezo**2/eps;Ap=1e-12;omega=2*pi*5e9;kk=omega*sqrt(rho/cD);hbar=hp/(2*pi)
def plate(Cb):
    Cs=Ct-Cb;Cser=Cb*Cs/Ct
    theta=atan(Ap*cD*kk/(2*Cser*alpha_p**2)) if Cb else pi/2
    dd=2*theta/kk;mass=rho*Ap*(dd/2-sin(kk*dd)/(2*kk));Cp=eps*Ap/dd
    xz=sqrt(hbar/(2*mass*omega));qz=sqrt(hbar*Ct*omega/2)
    g=(2*Cb/Ct*alpha_p*sin(theta)*xz*qz/hbar)/(2*pi)
    return dd,mass,Cp,g
root=brentq(lambda x:plate(x*1e-18)[3]-150000,0.1,3.0,xtol=1e-13)*1e-18
dd,mass,Cp1,gg=plate(root);Cg1=2/(1/root-1/Cp1);area1=Cg1*gap/epsilon0
assert plate(0)[3]==0 and plate(3e-18)[3]>150000 and 0<root<Cp1
result['capacitive_isolation_candidate']['retuned_ideal_1D_reference']={'mechanical_thickness_m':dd,'modal_mass_kg':mass,'piezo_capacitance_F':Cp1,'branch_capacitance_F':root,'each_gap_capacitance_F':Cg1,'cold_shunt_F':Ct-root,'gap_m':gap,'ideal_plate_area_m2':area1,'ideal_plate_side_m':sqrt(area1),'projected_G_Hz':gg,'projected_zero_charge_frequency_Hz':5e9,'note':'Numerical root of exact 1D zero-charge boundary equation; material values nominal, parallel-plate geometry neglects fringing; coupling to other modes and open electromagnetic geometry not certified.'}
(ROOT/'results_r09.json').write_text(json.dumps(result,indent=2)+'\n')
print('Retuned 1D reference:',result['capacitive_isolation_candidate']['retuned_ideal_1D_reference'])
