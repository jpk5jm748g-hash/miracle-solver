"""R06 local verification and procurement / calibration frontier. No laboratory data.
Reproduce: python verify_r06.py. Original R05 output remains unchanged.
"""
import csv,json,math,platform
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.stats import binom
from fractions import Fraction
from scipy.constants import c,h
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
R=Path(__file__).resolve().parent
v=json.loads((R/'verification_r05.json').read_text());g=v['overlaps']['product'];e0,e1=v['assumed_eta'].values();pstar=(6+math.sqrt(2))/8
# Complete unconditional score, factorized source/detector efficiency.
k=((e0+e1)/16+3*g*math.sqrt(e0*e1)/8)/.98**2
required=(pstar-.5)/k
p0=Fraction(929776695297,10**12);pdesign=.5+k*.98**2;pscore=lambda s,d:.5+k*s*d
# Prespecified finite experiment. Compute exact binomial tails for arbitrary rational p.
def exact_tail(n,m,p):
    a,b=p.numerator,p.denominator
    term=math.comb(n,m)*a**m*(b-a)**(n-m); acc=term
    for i in range(m,n):
        q,r=divmod(term*(n-i)*a,(i+1)*(b-a));assert r==0
        term=q;acc+=term
    return Fraction(acc,b**n)
tail=exact_tail(6000,5643,p0); assert tail<Fraction(1,2000)
# 97% IID power planning point with additional .003 switch model allowance.
lo,hi=0.,1.
for i in range(60):
    mid=(lo+hi)/2
    if binom.sf(5642,6000,mid)<.97:lo=mid
    else:hi=mid
p_plan=hi+.003;req_plan=(p_plan-.5)/k
# No-click is a random guess; even ideal routing cannot overcome insufficient s*d.
ideal_prod_required=2*(pstar-.5)
# Common forced admission with no calls on failure, independent of labels; example only.
h_adm=.8;common_null=.5+h_adm*(pstar-.5)
# Deadline: probability of >=1 herald = 1-exp(-rT). Per-herald quality cannot be improved by waiting.
# r is assumed, not measured. q is delivery given first herald.
q=.98;d=.98;r=1e5;h_needed=required/(q*d);T=-math.log1p(-h_needed)/r
# Spot-alignment theorem: a fixed proper rotation maps real and imaginary Pauli coefficients.
I=np.eye(2,dtype=complex);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]).astype(complex);P=(X+Y)/np.sqrt(2);Q=(X-Y)/np.sqrt(2);pa=np.array([X,Y,Z]);U=np.array([I,X,Y,Z,P,Q]);
def coeffs(U):
    rel=U@U[0].conj().T
    a=np.trace(rel,axis1=1,axis2=2)/2
    b=np.array([[np.trace(s@t)/2 for s in pa] for t in rel]).T
    return a,np.column_stack((b.real,b.imag))
def alignment(A,B):
    a,V=coeffs(A);b,W=coeffs(B)
    S,L,T=np.linalg.svd(V@W.T);D=np.diag([1.,1.,np.linalg.det(S@T)]);O=S@D@T
    return {'trace_residual':float(np.max(abs(a-b))), 'gram_residual':float(np.max(abs(V.T@V-W.T@W))), 'proper_rotation_residual':float(np.max(abs(V-O@W))), 'det_rotation':float(np.linalg.det(O))},O
rng=np.random.default_rng(20261212)
def unitary():
    A=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2));Q,R=np.linalg.qr(A);return Q@np.diag(np.diag(R)/abs(np.diag(R)))
max_align=0.;max_gram=0.
for j in range(200):
    L,Rr=unitary(),unitary();B=np.array([L@u@Rr for u in U]);a,_=alignment(U,B);max_align=max(max_align,a['proper_rotation_residual'],a['trace_residual']);max_gram=max(max_gram,a['gram_residual'])
assert max_align<1e-12 and max_gram<1e-12
# Exact counterexample: same ordinary channel tomography, different spot phases.
S0=sp.eye(2); SX=sp.Matrix([[0,1],[1,0]]);SY=sp.Matrix([[0,-sp.I],[sp.I,0]]);SZ=sp.diag(1,-1)
# Flip the sign only of X. Preserves Gram, but reverses orientation of X,Y,Z.
V=sp.eye(3);W=sp.diag(-1,1,1);assert V.T*V==W.T*W and V.det()==-W.det()
for G in [S0,SX,SY,SZ]:assert (-G).conjugate().T*(-G)==G.conjugate().T*G
B=U.copy();B[1]*=-1;bad,_=alignment(U,B);assert bad['proper_rotation_residual']>0.1
# For actual phase-flip example choose I,X,Y,Z only (no P,Q): equal relative coefficient Gram, wrong orientation.
ori,_=alignment(U[:4],B[:4]);assert ori['gram_residual']<1e-12 and ori['proper_rotation_residual']>0.1
# Phase-centered retarder: exact operator-norm identities for angle and retardance changes.
def ret(t,d):
    return np.cos(d/2)*I-1j*np.sin(d/2)*(np.cos(2*t)*Z+np.sin(2*t)*X)
max_ret=0.
for t,d,a,b in rng.uniform(-math.pi,math.pi,size=(300,4)):
    A=ret(t+a,d);B=ret(t,d);C=ret(t+a,d+b)
    e=np.linalg.norm(A-B,2);f=np.linalg.norm(A-C,2)
    max_ret=max(max_ret,abs(e-2*abs(math.sin(d/2)*math.sin(a))),abs(f-2*abs(math.sin(b/4))))
    assert np.linalg.norm(C-B,2)<=e+f+1e-14
# six plates (three per oracle): uniform allocation .002 for both oracle calls.
# For angles a, retardance b and residual phase f per SLOT, worst gate bound 6*(2sin(a)+2sin(b/4))+4sin(f/2).
# Choose example budgets: .0008 angular + .0008 retardance + .0004 differential phase.
angle=math.asin(.0008/12);retard=4*math.asin(.0008/12);slot_phase=2*math.asin(.0004/4)
assert 12*math.sin(angle)+12*math.sin(retard/4)+4*math.sin(slot_phase/2)<=.00200000000001
# 35 mm CA fails R05 three-radius guard. For circular Gaussian with intensity exp(-2r^2/w^2),
# outside a disk of radius R centered on beam <= exp(-2(R-d)^2/w^2) if d<R.
w=v['coordinate_geometry']['max_radius_mm'];clearance={str(D):D/2-15-3*w for D in [35.,40.,40.6,45.]}
# Gaussian 3-radius upper clipping; this is not an entire optical scattering proof.
clip={str(D):math.exp(-2*((D/2-15)/w)**2) for D in [35.,40.,40.6,45.]}
# General linear coherent-field score model (arbitrary shared environment) test.
# Each branch vector includes polarization and environment, with unweighted branch norm <= 1.
# Common survival at ideal BS2 and complete pol readout: score q=2p++ - s, identity holds even if f0/f1 nonparallel.
max_score=0.
for _ in range(500):
    a=rng.normal(size=(2,5))+1j*rng.normal(size=(2,5));b=rng.normal(size=(2,5))+1j*rng.normal(size=(2,5));a*=rng.random()/np.linalg.norm(a);b*=rng.random()/np.linalg.norm(b)
    plus=(a+b)/2;minus=(a-b)/2
    probs=np.array([np.linalg.norm((plus[0]+plus[1])/np.sqrt(2))**2,np.linalg.norm((plus[0]-plus[1])/np.sqrt(2))**2,np.linalg.norm((minus[0]+minus[1])/np.sqrt(2))**2,np.linalg.norm((minus[0]-minus[1])/np.sqrt(2))**2]);s=probs.sum();
    x=(a[0]+a[1])/np.sqrt(2);y=(b[0]+b[1])/np.sqrt(2);qscore=(np.vdot(x,x).real+np.vdot(y,y).real+2*np.vdot(x,y).real-np.vdot(a,a).real-np.vdot(b,b).real)/2
    max_score=max(max_score,abs(qscore-(2*probs[0]-s)),abs(s-(np.linalg.norm(a)**2+np.linalg.norm(b)**2)/2))
assert max_score<1e-12
# label-conditioned admission posterior TV exact worst-case for 8 equiprobable labels, range [a,b].
a,b=Fraction(99,100),Fraction(1);tv=max(Fraction(j*(8-j),8)*(b-a)/(j*b+(8-j)*a) for j in range(9));assert tv==Fraction(1,398)
# zero observed failures: n exact rational such that Pr(no failure | p>=p_limit) <= alpha.
# Example conditional bad trial bound is not certified by aggregate data without exchangeability/drift assumptions.
alpha=Fraction(1,10000);pbad=Fraction(1,1000);n=math.ceil(math.log(float(alpha))/math.log1p(-float(pbad)));assert (1-pbad)**n<=alpha<(1-pbad)**(n-1)
result={'scope':'local calculations only; no procurement, external solver, fabrication or measurement','runtime':{'python':platform.python_version(),'numpy':np.__version__,'sympy':sp.__version__},'R05_common_source_detector_coefficient':k,'required_product_ideal_null':required,'source_at_detector98':required/.98,'detector_at_source98':required/.98,'universal_perfect_optics_product_threshold':ideal_prod_required,'planned_97percent_power_target_score_before_allowance':p_plan,'product_for_97percent_planning_power':req_plan,'source_at_detector98_for_97percent_planning_power':req_plan/.98,'scores':{f's{s:.2f}_d{d:.2f}':pscore(s,d) for s,d in [(.98,.98),(.98,.90),(.8,.98),(.8,.90)]},'common_forced_admission_example_null':common_null,'illustrative_first_herald_deadline_us':1e6*T,'illustrative_herald_rate_Hz':r,'illustrative_conditional_delivery':q,'admission_probability_threshold':h_needed,'exact_R05_tail':float(tail),'spot_alignment_cases':200,'spot_alignment_max_residual':max_align,'spot_gram_residual':max_gram,'phase_counterexample':ori,'retarder_norm_max_residual':max_ret,'equal_allocation_angle_deg':math.degrees(angle),'equal_allocation_retardance_rad':retard,'per_slot_differential_phase_rad':slot_phase,'aperture_3w_margin_mm':clearance,'gaussian_clipping_upper_bound':clip,'arbitrary_field_score_max_residual':max_score,'admission_posterior_TV_99_to_100percent':str(tv),'zero_failure_sample_count_for_0.001_at_0.0001':n,'supplier_power_example_1kW_J_per_trial_at_100Hz':10.0,'photon_energy_J':h*c/1550e-9}
(R/'verification_r06.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
# Production-qualification blueprint (not machining-ready): source and slot metrology fixture.
fig,ax=plt.subplots(figsize=(11.7,7.6));ax.set(xlim=(0,12),ylim=(0,8));ax.axis('off')
fig.patch.set_facecolor('white')
def box(x,y,w,h,t,subtitle='',color='#146b78'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.07,rounding_size=.08',fc='#f6fafb',ec=color,lw=1.5));ax.text(x+w/2,y+h*.66,t,ha='center',va='center',fontsize=10,weight='bold',color='#153344');ax.text(x+w/2,y+h*.29,subtitle,ha='center',va='center',fontsize=8,color='#405363')
def arrow(x,y,x1,y1,c='#41576a'):
    ax.add_patch(FancyArrowPatch((x,y),(x1,y1),arrowstyle='-|>',mutation_scale=12,lw=1.35,color=c))
ax.text(.25,7.7,'ICO R06  |  qualification fixture and acquisition isolation',fontsize=16,weight='bold',color='#143143')
ax.text(.25,7.3,'1550 nm  •  R05 centreline CAD retained  •  measurement connections, not a manufactured PCB',fontsize=9,color='#526575')
box(.4,5.8,2.25,.9,'Independent source','first herald / timeout');box(3.1,5.8,2.35,.9,'Polarization probe','H, V, D, R / reference');box(5.95,5.8,2.35,.9,'A or B fixture','two spots: ±15 mm');box(8.85,5.8,2.55,.9,'Coherent receiver','complex Jones / power')
for a,b in [(2.65,3.1),(5.45,5.95),(8.3,8.85)]:arrow(a,6.25,b,6.25)
ax.plot([4.3,4.3,10.1,10.1],[5.8,5.25,5.25,5.8],color='#bd7836',lw=1.4);ax.text(7.25,5.04,'common phase reference: not independent phase-blind tomography',fontsize=8,ha='center',color='#98551d')
box(.4,3.45,2.25,.95,'Sealed oracle RNG','label / fixed settle');box(3.1,3.45,2.35,.95,'Optical gate control','independent A/B inputs');box(5.95,3.45,2.35,.95,'R05 switch','freeze settings / lock');box(8.85,3.45,2.55,.95,'Time tagger / decoder','4 channels + herald')
for a,b in [(2.65,3.1),(5.45,5.95),(8.3,8.85)]:arrow(a,3.92,b,3.92)
box(.4,1.25,2.25,1.0,'Safety / watchdog','shutter defaults closed',color='#a64835');box(3.1,1.25,2.35,1.0,'Sealed raw log','no-click / multi-click');box(5.95,1.25,2.35,1.0,'Post-run audit','hashes + calibration');box(8.85,1.25,2.55,1.0,'Acceptance gate','no release without tests')
arrow(1.5,2.25,1.5,3.45,'#a64835');arrow(5.45,1.75,5.95,1.75);arrow(8.3,1.75,8.85,1.75);ax.plot([10.1,10.1,4.3,4.3],[3.45,2.75,2.75,2.25],color='#41576a',lw=1.1);arrow(4.3,2.75,4.3,2.25);ax.text(.4,.63,'Release gates: aperture / mount CAD, coherent spot alignment, source purity and delivery, detector loss and timing, leakage,',fontsize=9,color='#405363');ax.text(.4,.36,'then frozen no-discard trial acquisition. Real optical coatings, wiring and connector pinouts remain supplier-dependent.',fontsize=9,color='#405363')
fig.tight_layout();fig.savefig(R/'qualification_blueprint_r06.pdf',bbox_inches='tight');fig.savefig(R/'qualification_blueprint_r06.svg',bbox_inches='tight');fig.savefig(R/'qualification_blueprint_r06.png',dpi=160,bbox_inches='tight');plt.close(fig)
# Tradeoff map, precise analytical axes, hypothetical.
src=np.linspace(.8,1,301);det=np.linspace(.8,1,301);ss,dd=np.meshgrid(src,det);zz=.5+k*ss*dd
fig,ax=plt.subplots(figsize=(7,5.3));im=ax.contourf(ss*100,dd*100,zz*100,levels=np.linspace(78,97,20),cmap='viridis');co=ax.contour(ss*100,dd*100,zz*100,levels=[pstar*100,p_plan*100],colors=['white','#ffb44b'],linewidths=2);ax.clabel(co,fmt='%.2f%%',fontsize=9);ax.scatter([98,98,80],[98,90,98],c='white',edgecolors='#242424',s=45,zorder=3);ax.set(xlabel='Single-photon delivery (%)',ylabel='Detector efficiency (%)',title='R06 unconditional score frontier (R05 optical targets)');fig.colorbar(im,ax=ax,label='Predicted success (%)');fig.tight_layout();fig.savefig(R/'loss_frontier_r06.pdf');plt.close(fig)
