"""Engineering coordinate design, optical budget, process and statistical verification.
All dimensions / component transmissions are design targets, not measurements.
Run with Python 3, numpy, sympy, scipy, matplotlib. No specialist solver.
"""
from pathlib import Path
import math, json, csv, platform, sys
import numpy as np
import sympy as sp
from scipy.stats import binom
from scipy.constants import c,h
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parent
# Two spatial tracks through each *same physical* wide-aperture module.
# Coordinates = beam/reflecting-surface centres, mm; no drilling release.
S=(100,450); F=(1050,450)
paths={
 'AB':[S,(160,450),(160,285),(780,285),(780,525),(330,525),(330,585),(900,585),(900,450),F],
 'BA':[S,(100,615),(820,615),(820,375),(370,375),(370,315),(1050,315),F]}
spots={'AB':[(500,285),(500,585)],'BA':[(500,615),(500,315)]}
trim={'AB':[(220,285),(240,285),(260,285),(390,585),(415,585),(440,585),(935,450),(955,450),(975,450)],
      'BA':[(220,615),(240,615),(260,615),(390,315),(415,315),(440,315),(1050,350),(1050,380),(1050,410)]}
# Source and detector equipment is external to optical board; last points are fibre pickup centres.
readout={'C+':[F,(1090,450),(1140,450),(1180,450)],'C+ T-':[(1140,450),(1140,500)],
         'C-':[F,(1050,500),(1050,550),(1050,600)],'C- T-':[(1050,550),(1100,550)]}
rows=[]
def add(id,kind,x,y,nx='',ny='',notes=''):
    rows.append([id,kind,x,y,75,nx,ny,notes])
add('BS1','NPBS',*S,1/math.sqrt(2),-1/math.sqrt(2),'Input control preparation; common 50:50 NPBS')
add('BS2','NPBS',*F,1/math.sqrt(2),-1/math.sqrt(2),'Control interference; phase convention set by calibration')
add('IN','collimator',30,450,notes='1550 nm event-ready single photon delivery')
add('H0','HWP',60,450,notes='Prepare +X, calibrate before BS1')
for name,p in paths.items():
    for i in range(1,len(p)-1):
        d=np.array(p[i])-p[i-1]; d=d/np.linalg.norm(d)
        e=np.array(p[i+1])-p[i]; e=e/np.linalg.norm(e)
        n=(d-e)/np.linalg.norm(d-e)
        assert np.linalg.norm(d-2*np.dot(d,n)*n-e)<1e-12
        notes='45 deg mirror; normal sign arbitrary'
        if name=='AB' and i in (3,4): notes+='; paired coarse delay carriage +/-5 mm along x'
        if name=='AB' and i==8: notes+='; PZT fine trim, calibrate beam walk'
        add(f'M{name}{i:02}','mirror',*p[i],*n,notes)
    for i,(x,y) in enumerate(trim[name],1):
        add(f'PC{name}{i:02}',('QWP','HWP','QWP')[(i-1)%3],x,y,notes='fixed route polarization compensation; set independent of oracle label')
for gate,y in [('A',300),('B',600)]:
    for i,x in enumerate((480,500,520)):
        add(gate+str(i+1),('QWP','HWP','QWP')[i],x,y,1,0,'shared motorized 2-spot plate; clear aperture >=40 mm; spots +/-15 mm')
for id,kind,x,y in [('HX+','HWP',1090,450),('PBS+','PBS',1140,450),('HX-','HWP',1050,500),('PBS-','PBS',1050,550),('D++','pickup',1180,450),('D+-','pickup',1140,500),('D-+','pickup',1050,600),('D--','pickup',1100,550)]:
    add(id,kind,x,y,notes='HWP 22.5 deg in calibrated local basis; PBS H maps T+, V maps T-; fibre pickups to detectors' if kind!='pickup' else 'external SNSPD channel')
with (ROOT/'optical_coordinates_r05.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['id','component','x_mm','y_mm','beam_height_mm','normal_x','normal_y','notes']);w.writerows(rows)
def length(p):return sum(math.dist(a,b) for a,b in zip(p,p[1:]))
def distance_to_segment(p,a,b):
    p,a,b=map(lambda x:np.asarray(x,dtype=float),(p,a,b)); d=b-a
    t=np.clip(np.dot(p-a,d)/np.dot(d,d),0,1)
    return np.linalg.norm(p-a-t*d)
lengths={k:length(v) for k,v in paths.items()}
assert set(lengths.values())=={2450.0}
# Ray distance from source BS to each gate: ordered along polyline.
def along(p,pt):
    v=0
    for a,b in zip(p,p[1:]):
        if distance_to_segment(pt,a,b)<1e-9:return v+math.dist(a,pt)
        v+=math.dist(a,b)
    raise ValueError(pt)
gate_dist={k:[along(paths[k],x) for x in spots[k]] for k in paths}
assert gate_dist['AB']==gate_dist['BA']==[565.0,1765.0]
clearances=[]
for k,p in paths.items():
    for i,m in enumerate(p[1:-1],1):
        for l,other in paths.items():
            for j,(a,b) in enumerate(zip(other,other[1:])):
                if k==l and j in [i-1,i]:continue
                clearances.append(distance_to_segment(m,a,b))
assert min(clearances)>=30-1e-9
# check every compensation plate meets its own track and no other track centreline
for k,ps in trim.items():
    for p in ps:
        along(paths[k],p)
        assert min(distance_to_segment(p,a,b) for a,b in zip(paths['BA' if k=='AB' else 'AB'],paths['BA' if k=='AB' else 'AB'][1:]))>=30-1e-9
# Check physical aperture model: 40mm clear diameter, two spots + 3w margin.
lam=1550e-9; L=2.45; w0=math.sqrt(lam*L/(2*math.pi)); wmax=math.sqrt(2)*w0
assert 15+3*wmax*1000<20
# exact polarization retarder settings
I=sp.eye(2); X=sp.Matrix([[0,1],[1,0]]); Y=sp.Matrix([[0,-sp.I],[sp.I,0]]); Z=sp.diag(1,-1)
P=(X+Y)/sp.sqrt(2); Q=(X-Y)/sp.sqrt(2)
ops={'I':I,'X':X,'Y':Y,'Z':Z,'P':P,'Q':Q}
settings={'I':(0,0,0),'X':(135,45,45),'Y':(135,90,45),'Z':(90,0,0),'P':(135,67.5,45),'Q':(135,22.5,45)}
def retarder(deg,phase):
    t=sp.Rational(str(deg))*sp.pi/180
    R=sp.Matrix([[sp.cos(t),-sp.sin(t)],[sp.sin(t),sp.cos(t)]])
    return R*sp.diag(1,phase)*R.T
angles=[]
for name,(a,b,d) in settings.items():
    U=(retarder(d,sp.I)*retarder(b,-1)*retarder(a,sp.I)).applyfunc(sp.simplify)
    phase=sp.simplify(sp.trace(ops[name].H*U)/2)
    assert sp.simplify(phase*sp.conjugate(phase))==1
    assert (U-phase*ops[name]).applyfunc(sp.simplify)==sp.zeros(2)
    angles.append([name,a,b,d,str(phase)])
with (ROOT/'gate_angles_r05.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['unitary','QWP1_deg','HWP_deg','QWP2_deg','global_phase']);w.writerows(angles)
# Hardware allocations. They are intentionally stringent and must be measured.
# eta_src incorporates herald delivery, photon gate and preparation at BS1 input.
alloc={'source_delivery':0.98,'npbs_each':0.997,'mirror_each':0.999,'retarder_each':0.998,
       'analyzer_pbs':0.997,'output_pickup':0.99,'detector':0.98}
# 6 gate plates + 9 fixed compensation plates + H0 + analyzer HWP = 17 plates.
# source_delivery includes H0? no, H0 is counted separately below.
eta={k:alloc['source_delivery']*alloc['npbs_each']**2*alloc['mirror_each']**(len(p)-2)*alloc['retarder_each']**17*alloc['analyzer_pbs']*alloc['output_pickup']*alloc['detector'] for k,p in paths.items()}
# Gaussian overlap factors. sigma_lambda 0.1 nm RMS, angular-frequency RMS.
sigma_l=0.1e-9; sig=2*math.pi*c*sigma_l/lam**2*1e-12 # rad/ps
Dt=1.0; D=2.0; s=sig**2; phase_sd=.08; d=50e-6; theta=20e-6
G_time=(1+D**2*s**2)**(-.25)*math.exp(-s*Dt**2/(2*(1+D**2*s**2)))
G_phi=math.exp(-phase_sd**2/2)
# Conservative for equal matched beam curvature at recombiner: w in [w0,wmax], independently use worst exponent.
G_space=math.exp(-d*d/(2*w0*w0)-(2*math.pi/lam*wmax*theta)**2/8)
g=G_time*G_phi*G_space
pstar=(6+math.sqrt(2))/8
p_prod=lambda x:.5+.25*max((1+3*x)/2,math.sqrt(1+x*x))
p_fixed=lambda e0,e1,g:.5+(e0+e1)/16+3*g*math.sqrt(e0*e1)/8
p_design=p_fixed(eta['AB'],eta['BA'],g)
K=np.array([[eta['AB'],3*g*math.sqrt(eta['AB']*eta['BA'])],[3*g*math.sqrt(eta['AB']*eta['BA']),eta['BA']]])
eval,evec=np.linalg.eigh(K);p_qopt=.5+eval[-1]/8;qopt=float(evec[0,-1]**2)
# A product-state global optimum proof is in manuscript. Independent grid check on Bloch circle.
res=0
for x in np.linspace(0,1,101):
    a=np.linspace(0,np.pi/2,4001); xx=np.cos(a);yy=np.sin(a)
    nplus=np.maximum(x,.5*np.sqrt((1+x)**2*xx**2+(1-x)**2*yy**2))
    nminus=np.maximum(x,.5*np.sqrt((1-x)**2*xx**2+(1+x)**2*yy**2))
    p=.5+.25*np.max(nplus+nminus); res=max(res,abs(p-p_prod(x)))
assert res<1e-12
# W: AI AO BI BO F; F=(control,target) + common vacuum (5D), trace=4.
psi=np.array([1,1],complex)/np.sqrt(2)
w0v=np.zeros((2,2,2,2,2,2),complex);w1v=w0v.copy()
for r in range(2):
 for a in range(2):
  for b in range(2):
   w0v[r,a,a,b,0,b]=psi[r];w1v[a,b,r,a,1,b]=psi[r]
u,v=w0v.ravel(),w1v.ravel()
W=.5*(np.outer(u,u.conj())+np.outer(v,v.conj())+g*np.outer(u,v.conj())+g*np.outer(v,u.conj()))
W=W.reshape(16,4,16,4)
Lop=np.diag(np.repeat(np.sqrt([eta['AB'],eta['BA']]),2))
WW=np.zeros((16,5,16,5),complex)
WW[:,:4,:,:4]=np.einsum('fa,iajb,gb->ifjg',Lop,W,Lop.conj())
WW[:,4,:,4]=np.einsum('iajb,ba->ij',W,np.eye(4)-Lop.conj().T@Lop)
W80=WW.reshape(80,80)
pa=[np.asarray(ops[k],complex) for k in ('I','X','Y','Z')]
base=[np.eye(4)/2]+[np.kron(a,b) for a in pa for b in pa[1:]]
Wsum=np.trace(WW,axis1=1,axis2=3)
resnorm=max(abs(np.trace(Wsum@np.kron(F0.T,G0.T))-(i==j==0)) for i,F0 in enumerate(base) for j,G0 in enumerate(base))
assert resnorm<1e-12 and abs(np.trace(W80)-4)<1e-12 and np.linalg.eigvalsh(W80).min()>-1e-12
# Decision: T- => anticommuting; otherwise sign C. Vacuum random.
plus=np.outer(psi,psi.conj());Eplus=np.zeros((5,5),complex);Eplus[:4,:4]=np.kron(plus,plus);Eplus[4,4]=.5
pairs=[('X','X',1),('Y','Y',1),('X','I',1),('I','X',1),('P','Q',0),('Q','P',0),('Y','Z',0),('Z','Y',0)]
pa_np={k:np.array(x,complex) for k,x in ops.items()}
resdirect=0;scores=[]
for a,b,label in pairs:
    A,B=pa_np[a],pa_np[b]
    j=np.kron(A.T.ravel(),B.T.ravel())
    rho=np.einsum('i,ifjg,j->fg',j,WW,j.conj())
    xx=B@A@psi;yy=A@B@psi
    direct=np.zeros((5,5),complex)
    direct[:2,:2]=eta['AB']*.5*np.outer(xx,xx.conj());direct[2:4,2:4]=eta['BA']*.5*np.outer(yy,yy.conj())
    direct[:2,2:4]=g*.5*math.sqrt(eta['AB']*eta['BA'])*np.outer(xx,yy.conj());direct[2:4,:2]=direct[:2,2:4].conj().T
    direct[4,4]=1-(eta['AB']+eta['BA'])/2
    resdirect=max(resdirect,float(np.max(np.abs(rho-direct))))
    scores.append(float(np.trace(rho@(Eplus if label else np.eye(5)-Eplus)).real))
assert resdirect<1e-12 and abs(np.mean(scores)-p_design)<1e-12
np.savez_compressed(ROOT/'r05_product_process.npz',W=W80,decision_plus=Eplus,eta=list(eta.values()),g=g,labels=np.array(pairs,dtype=str),scores=scores)
# Bad-trial probability bound beta must hold conditionally by history; no calibrated value asserted.
beta=.001; delta=.003; oracle_delta=.002; null=pstar+beta+oracle_delta
# certified rational upper rounded conservatively (integer binomial exact arithmetic).
from fractions import Fraction
# pstar < 0.926776695297 by rational sqrt(2) bound; use additive coupling penalty.
p0=Fraction(929776695297,10**12);assert float(p0)>null
assert (8*(p0-Fraction(3,1000))-6)**2>2
n=6000; alpha=.0005
kmin=next(k for k in range(int(n*float(p0)),n+1) if binom.sf(k-1,n,float(p0))<=alpha)
# Exact integer recurrence for tail; avoid converting huge integers to decimal strings.
a,b=p0.numerator,p0.denominator
term=math.comb(n,kmin)*a**kmin*(b-a)**(n-kmin);total=term
for k in range(kmin,n):
    numerator=term*(n-k)*a;denom=(k+1)*(b-a);assert numerator%denom==0
    term=numerator//denom;total+=term
assert total*2000<=b**n
prev=math.comb(n,kmin-1)*a**(kmin-1)*(b-a)**(n-kmin+1)
assert (total+prev)*2000>b**n
# Probability prediction including a bounded mean score degradation delta. Not a confidence statement.
p_lower=p_design-delta
stat={'bad_trial_bound_target':beta,'oracle_comparator_error_target':oracle_delta,'score_error_target':delta,'null_bound_rational':str(p0),'n':n,'alpha':alpha,'calibration_failure_budget':.0005,'minimum_successes':kmin,'exact_binomial_tail':float(Fraction(total,b**n)),'planned_score_lower':p_lower,'iid_power_at_planned_lower':float(binom.sf(kmin-1,n,p_lower))}
log={'basis_R04_manifest_entries':23,'prior_replays':'R01-R04 PASS (separate actual command execution)','python':platform.python_version(),'numpy':np.__version__,'sympy':sp.__version__, 'coordinate_geometry':{'lengths_mm':lengths,'gate_distances_mm':gate_dist,'nominal_min_mirror_ray_clearance_mm':float(min(clearances)),'arrival_gate_ns':[v*1e6/c for v in gate_dist['AB']],'flight_ns':2450*1e6/c,'beam_waist_mm':w0*1000,'max_radius_mm':wmax*1000,'3w_aperture_margin_mm':20-15-3*wmax*1000},'angles_exact':'PASS','balanced_product_optimum_grid_residual':float(res),'optical_allocation':alloc,'assumed_eta':eta,'rms_sigma_lambda_nm':.1,'rms_sigma_omega_rad_per_ps':sig,'overlaps':{'time_dispersion':G_time,'phase':G_phi,'space':G_space,'product':g},'path_rms_nm':lam*phase_sd/(2*math.pi)*1e9,'predicted_score':p_design,'optimized_fixed_decoder_score':p_qopt,'q_opt':qopt,'pstar':pstar,'visibility_threshold_lossless_product':(1+math.sqrt(2))/3,'required_equal_survival_at_design_g':(pstar-.5)/(.125+.375*g),'process':{'dimension':80,'trace':float(np.trace(W80).real),'normalization_residual':float(resnorm),'min_eigenvalue':float(np.linalg.eigvalsh(W80).min()),'independent_link_residual':resdirect,'scores':scores},'statistics':stat,'photon_energy_J':h*c/lam,'scope':'design targets, idealized paraxial and quantum model; no measured component, physical fabrication or external solver run'}
(ROOT/'verification_r05.json').write_text(json.dumps(log,indent=2)+'\n')
# Planar blueprint, vector SVG and PDF. Legend and gate labels kept outside beam footprints.
fig,ax=plt.subplots(figsize=(11.6,8.1));ax.set_xlim(0,1200);ax.set_ylim(0,900);ax.set_aspect('equal');ax.set_facecolor('#f8fafc')
ax.set_xticks(np.arange(0,1201,100));ax.set_yticks(np.arange(0,901,100));ax.grid(color='#d6dde5',lw=.5);ax.set_xlabel('x (mm)');ax.set_ylabel('y (mm)')
colors={'AB':'#12639b','BA':'#bf6728'}
for name,p in paths.items():
    arr=np.array(p);ax.plot(arr[:,0],arr[:,1],color=colors[name],lw=2,zorder=2,label=f'{name[0]} → {name[1]}  |  2450 mm')
    for i,(a0,b0) in enumerate(zip(p,p[1:])):
        a0,b0=np.array(a0),np.array(b0)
        if np.linalg.norm(b0-a0)>80:
            mid=(a0+b0)/2;vdir=(b0-a0)/np.linalg.norm(b0-a0)
            ax.annotate('',mid+15*vdir,mid-15*vdir,arrowprops={'arrowstyle':'-|>','color':colors[name],'lw':1.5})
for id,kind,x,y,z,nx,ny,note in rows:
    if kind=='mirror':
        # mirror tangent orthogonal to normal
        tx,ty=-float(ny),float(nx);ax.plot([x-10*tx,x+10*tx],[y-10*ty,y+10*ty],color='#132638',lw=2.8,zorder=5)
        # abbreviated mirror ID
        ax.text(x+9,y+10,id.replace('MAB','a').replace('MBA','b'),fontsize=6.4,color=colors['AB' if id.startswith('MAB') else 'BA'])
    elif id in ['BS1','BS2']:
        ax.add_patch(Rectangle((x-9,y-9),18,18,fc='white',ec='#132638',zorder=5));ax.plot([x-8,x+8],[y-8,y+8],c='#132638',lw=1,zorder=6);ax.text(x+10,y-24,id,fontsize=8,weight='bold')
    elif id in ['A1','A2','A3','B1','B2','B3']:
        ax.add_patch(Rectangle((x-3,y-23),6,46,fc='#80bdb6',ec='#245650',zorder=3))
    elif id.startswith('PC'):
        if x==1050: ax.plot([x-8,x+8],[y,y],color='#6b7280',lw=1.6,zorder=4)
        else: ax.plot([x,x],[y-8,y+8],color='#6b7280',lw=1.6,zorder=4)
    elif kind=='pickup':ax.add_patch(Circle((x,y),7,fc='#153b4d',zorder=5));ax.text(x-10 if x>1150 else x+10,y+10,id,fontsize=7,ha='right' if x>1150 else 'left')
    elif kind in ['HWP','PBS','collimator']:
        ax.add_patch(Rectangle((x-6,y-6),12,12,fc='#d8d4f2',ec='#514579',zorder=5));ax.text(x+6,y-17,id,fontsize=6.8,ha='left')
for label,y in [('Shared A / QHQ',300),('Shared B / QHQ',600)]:
    ax.add_patch(Rectangle((468,y-32),64,64,fill=False,ec='#245650',ls='--',lw=1.1,zorder=4));ax.text(500,y-49,label,fontsize=8,ha='center',weight='bold',color='#245650')
for p in readout.values():
    ar=np.array(p);ax.plot(ar[:,0],ar[:,1],color='#514579',lw=1.3,zorder=1)
ax.plot([30,100],[450,450],color='#514579',lw=1.3)
ax.text(22,487,'Input',fontsize=8)
ax.annotate('Coarse delay carriage\nmove pair along x',xy=(780,525),xytext=(690,710),fontsize=9,ha='center',arrowprops={'arrowstyle':'->','color':'#334155'})
ax.annotate('Fine phase trim (PZT)',xy=(900,450),xytext=(815,655),fontsize=8,ha='center',arrowprops={'arrowstyle':'->','color':'#334155'})
ax.legend(loc='upper left',bbox_to_anchor=(.02,.98),frameon=True,fontsize=9)
ax.text(20,30,'Beam height: 75 mm  |  shared gate spots: 30 mm apart  |  dimensions at reflecting surfaces\nNominal ray layout only. Mechanical footprints, coating phase and actual throughput require vendor CAD and metrology.',fontsize=8,color='#475569')
fig.suptitle('ICO R05  /  dual-spot, same-direction optical switch',x=.15,ha='left',fontsize=16,weight='bold')
fig.tight_layout(rect=[0,0,1,.95]);fig.savefig(ROOT/'optical_blueprint_r05.pdf',bbox_inches='tight');fig.savefig(ROOT/'optical_blueprint_r05.svg',bbox_inches='tight');fig.savefig(ROOT/'optical_blueprint_r05.png',dpi=160,bbox_inches='tight');plt.close(fig)
# Minimal interoperable ASCII DXF R12, units mm; model-space coordinates unscaled.
dxf=['0','SECTION','2','HEADER','9','$ACADVER','1','AC1009','0','ENDSEC','0','SECTION','2','ENTITIES']
def line(layer,a,b):
    dxf.extend(['0','LINE','8',layer,'10',str(a[0]),'20',str(a[1]),'30','0','11',str(b[0]),'21',str(b[1]),'31','0'])
def circ(layer,x,y,r):dxf.extend(['0','CIRCLE','8',layer,'10',str(x),'20',str(y),'30','0','40',str(r)])
def text(layer,x,y,s):dxf.extend(['0','TEXT','8',layer,'10',str(x),'20',str(y),'30','0','40','5','1',s])
for p in [[(0,0),(1200,0),(1200,900),(0,900),(0,0)]]:
 for a,b in zip(p,p[1:]):line('BOARD',a,b)
for k,p in {**paths,**readout}.items():
 for a,b in zip(p,p[1:]):line('RAY_'+k.replace('+','P').replace('-','M').replace(' ','_'),a,b)
line('INPUT',(30,450),S)
for id,kind,x,y,z,nx,ny,note in rows:
    if kind=='mirror':
        tx,ty=-float(ny),float(nx);line('MIRRORS',(x-10*tx,y-10*ty),(x+10*tx,y+10*ty))
    elif id in ['A1','A2','A3','B1','B2','B3']:line('SHARED_PLATES',(x,y-23),(x,y+23))
    else:circ('CENTRES',x,y,5)
    text('LABELS',x+7,y+8,id)
dxf.extend(['0','ENDSEC','0','EOF']);(ROOT/'optical_layout_r05.dxf').write_text('\n'.join(dxf)+'\n')
print(json.dumps(log,indent=2))
