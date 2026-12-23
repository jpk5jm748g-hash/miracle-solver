"""R09: internal numerical diagnostics and explicit geometry. Not external solver evidence."""
from pathlib import Path
import json, math, random
import numpy as np
from scipy.special import roots_hermite, eval_hermite, gammaln
from scipy.stats import binom
from scipy.optimize import brentq
P=Path(__file__).resolve().parent
out={}
# Pure-state optimal readiness ROC: compare constructive effects to exact probabilities.
rng=np.random.default_rng(20261212);err=0.;checks=0
for _ in range(500):
    c=float(rng.uniform(.0001,.9999)); b=float(rng.uniform(0,1)); u=np.array([c,np.sqrt(1-c*c)])
    if b<c*c:
        v=np.array([np.sqrt(b),np.sqrt(1-b)]); E=np.outer(v,v)
        s=(c*np.sqrt(b)+np.sqrt((1-c*c)*(1-b)))**2
    else:
        E=np.outer(u,u)+(b-c*c)/(1-c*c)*(np.eye(2)-np.outer(u,u));s=1.
    ev=np.linalg.eigvalsh(E);assert ev.min()>-1e-12 and ev.max()<1+1e-12
    err=max(err,abs(E[0,0]-b),abs(u@E@u-s));checks+=1
assert err<1e-12
q=.98739365;s=.999; B=100; n=100; M=108; target=.99; eta=.8;theta=.1
np_min=-math.log1p(-s)/(4*eta*math.sin(theta/2)**2)
a=q*s
A=float(binom.sf(n-1,M,a)**B)
h_req=math.exp(math.log(target/A)/(B*n)) if A>=target else None
H=6.62607015e-34;C=299792458.;wavelength=1.55e-6;Ep=H*C/wavelength
Pprobe=B*M*1e6*np_min*Ep
# Exact one-dimensional solve of max false-ready probability using actual binomial availability.
def all_ready(b):
    aa=q*s+(1-q)*b; pi=q*s/aa
    return float(binom.sf(n-1,M,aa)**B)*pi**(B*n)
bmax=brentq(lambda b:all_ready(b)-target,0,1)
# Check monotonicity analytically: condition on true positive and false positive counts, extra false flags can only dilute random selection.
assert all_ready(0)>=target and abs(all_ready(bmax)-target)<1e-10
out['readiness']=dict(cases=checks,max_constructed_effect_error=err,q=q,s=s,M=M,B=B,n=n,zero_false_probe_photons=np_min,phase_rad=theta,probe_transmission=eta,availability=A,post_flag_h_required=h_req,max_false_positive_with_perfect_downstream=bmax,probe_wavelength_m=wavelength,probe_energy_per_candidate_J=np_min*Ep,probe_power_W_at_1MHz=Pprobe,photon_energy_fraction_upper_if_probe_not_recovered=(B*n)/(B*M*np_min))
# Positive Gaussian quadrature for unequal harmonic curvatures and rotated modes.
# Energies in a dimensionless oscillator convention hbar=1 and unit masses.
def overlaps(Ng,Ne,order):
    wg=np.array([1.,1.4]); we=np.array([1.2,.85]); ang=.37
    R=np.array([[np.cos(ang),-np.sin(ang)],[np.sin(ang),np.cos(ang)]])
    dg=np.zeros(2);de=np.array([.4,-.2]);A=np.diag(wg);B=R@np.diag(we)@R.T
    C=(A+B)/2; mu=np.linalg.solve(A+B,A@dg+B@de)
    const=.5*(dg@A@dg+de@B@de-mu@(A+B)@mu)
    vals,Q=np.linalg.eigh(C); Cminushalf=Q@np.diag(1/np.sqrt(vals))@Q.T
    z,w=roots_hermite(order);Z=np.stack(np.meshgrid(z,z,indexing='ij'),-1).reshape(-1,2)
    weights=np.outer(w,w).ravel()/np.sqrt(np.linalg.det(C))*np.exp(-const)
    x=mu+Z@Cminushalf.T
    def basis(freq,rot,center,N):
        u=(x-center)@rot*np.sqrt(freq); cols=[]; energies=[]
        for i in range(N):
            for j in range(N):
                k=np.array([i,j]);norm=np.exp(.25*np.sum(np.log(freq/np.pi))-.5*np.sum(k*np.log(2)+gammaln(k+1)))
                cols.append(norm*eval_hermite(i,u[:,0])*eval_hermite(j,u[:,1]));energies.append(float(freq@(k+.5)))
        return np.array(cols).T,np.array(energies)
    G,Eg=basis(wg,np.eye(2),dg,Ng);E,Ee=basis(we,R,de,Ne)
    O=(G.T*weights)@E
    return O,Eg,Ee,wg,we
beta=1.5;etaE=.08;delta=1.8;rows=[]
for Ng,Ne in [(4,6),(6,10),(8,14),(10,18)]:
    # degree total at most 2(Ng-1)+2(Ne-1); order >= Ng+Ne-1 suffices
    O,Eg,Ee,wg,we=overlaps(Ng,Ne,Ng+Ne+3)
    O2,*_=overlaps(Ng,Ne,Ng+Ne+7)
    gap=float(np.max(abs(O-O2)));Pij=abs(O)**2
    p=np.prod(1-np.exp(-beta*wg))*np.exp(-beta*(Eg-.5*wg.sum()))
    missing_initial=max(0.,1-p.sum());missing_rows=1-Pij.sum(axis=1)
    assert np.min(missing_rows)>-1e-10
    missing_rows=np.maximum(missing_rows,0.) # suppress only round-off in diagnostic tail, not a physical correction
    X=delta+Eg[:,None]-Ee[None,:];L=etaE/(np.pi*(X*X+etaE*etaE))
    partial=float(np.sum(p[:,None]*Pij*L));missing_final=float(p@missing_rows)
    peak=1/(np.pi*etaE)
    upper=partial+peak*(missing_initial+missing_final)
    omitted_min=.5*we.sum()+Ne*we.min()
    distance=np.maximum(omitted_min-(delta+Eg),0)
    sharpened=partial+peak*missing_initial+float(np.sum(p*missing_rows*etaE/(np.pi*(distance**2+etaE**2))))
    assert partial<=sharpened+1e-12 and sharpened<=upper+1e-12
    rows.append(dict(initial_per_mode=Ng,final_per_mode=Ne,initial_missing=missing_initial,final_missing=missing_final,partial=partial,upper=upper,sharpened_upper=sharpened,overlap_quadrature_crosscheck=gap))
assert all(rows[i]['partial']<=rows[i+1]['partial']+1e-12 for i in range(len(rows)-1))
assert max(r['overlap_quadrature_crosscheck'] for r in rows)<1e-9
out['harmonic_rate']=dict(scope='dimensionless two-mode unequal curvature rotated harmonic example; exact formula, floating-point quadrature diagnostics',beta=beta,lorentzian_halfwidth=etaE,delta=delta,rows=rows)
# Construct explicit abstract two-layer Manhattan optical route from R08 netlist.
# nm coordinates, no foundry PDK. Each link has unique vertical column and unique two endpoint rows.
net=json.loads((P/'tile_netlist_r08.json').read_text()); sw=net['switches']; wires=net['wires']; stages=net['stages']; pitch=2000; W=30000; trackgap=(128+1)*pitch; step=W+trackgap
ports={}; macros=[]
for stage in range(stages):
    names=sorted(k for k,v in sw.items() if v['stage']==stage)
    assert len(names)==64
    x=stage*step
    for j,name in enumerate(names):
        y=4*j*pitch
        macros.append(dict(id=name,stage=stage,box_nm=[x,y-pitch//4,x+W,y+3*pitch+pitch//4]))
        for i,p0 in enumerate(sw[name]['inputs']):ports[p0]=[x,y+(2*i+1)*pitch]
        for i,p0 in enumerate(sw[name]['outputs']):ports[p0]=[x+W,y+2*i*pitch]
paths=[];lengths={};lookup={p:s for s,v in sw.items() for p in v['inputs']+v['outputs']}
for stage in range(stages-1):
    ww=sorted((a,b) for a,b in wires if sw[lookup[a]]['stage']==stage)
    assert len(ww)==128
    ys=[];xs=[]
    for j,(a,b) in enumerate(ww):
        xa,ya=ports[a];xb,yb=ports[b];xm=xa+(j+1)*pitch
        assert xa<xm<xb and ya!=yb
        ys.extend([ya,yb]);xs.append(xm)
        L=(xm-xa)+abs(yb-ya)+(xb-xm)
        lengths[(a,b)]=L
        paths.append(dict(src=a,dst=b,stage=stage,segments_nm=[['H',xa,ya,xm,ya],['V',xm,ya,xm,yb],['H',xm,yb,xb,yb]],interlayer_couplers_nm=[[xm,ya],[xm,yb]],length_nm=L))
    assert len(set(ys))==256 and len(set(xs))==128
    assert min(np.diff(sorted(ys)))>=pitch and min(np.diff(sorted(xs)))>=pitch
# All individual paths through ideal switches: min/max lengths with dynamic programming.
lo={p:0 for p in net['inputs']};hi=lo.copy()
for st in range(stages):
    for s0,v in sw.items():
        if v['stage']!=st:continue
        for p0 in v['outputs']:
            lo[p0]=min(lo[a] for a in v['inputs']);hi[p0]=max(hi[a] for a in v['inputs'])
    for a,b in wires:
        if sw[lookup[a]]['stage']==st:
            lo[b]=lo[a]+lengths[(a,b)];hi[b]=hi[a]+lengths[(a,b)]
minL=min(lo[p] for p in net['outputs']);maxL=max(hi[p] for p in net['outputs'])
assert minL>0 and maxL>=minL
layout=dict(scope='abstract two-layer routing coordinates; no physical vertical-coupler or switch macro, no PDK, no fabrication release',units='nm',layers={'H':'horizontal waveguide abstract plane','V':'vertical waveguide abstract plane'},track_pitch_nm=pitch,test_waveguide_width_nm=500,assumed_coupler_footprint_nm=1000,switch_box_width_nm=W,macros=macros,ports_nm=ports,paths=paths,tile_bbox_nm=[0,-pitch//2,(stages-1)*step+W,256*pitch-pitch//2],min_route_external_length_nm=minL,max_route_external_length_nm=maxL)
(P/'physical_route_r09.json').write_text(json.dumps(layout,indent=2)+'\n')
# Exact product budget under independent scalar loss, not a coherent multiport guarantee.
budget=-10*math.log10(h_req)
# illustrative assumed losses (dB/switch, dB/transition, dB/cm):
ls,lv,ap=.001,.001,.1
minloss=stages*ls+2*(stages-1)*lv+ap*minL/1e7
maxloss=stages*ls+2*(stages-1)*lv+ap*maxL/1e7
out['route']=dict(stages=stages,switches=len(macros),links=len(paths),optical_transitions_per_route=2*(stages-1),routing_min_nm=minL,routing_max_nm=maxL,bbox_nm=layout['tile_bbox_nm'],track_pitch_nm=pitch,abstract_width_nm=500,abstract_same_layer_edge_spacing_nm=pitch-500,postflag_budget_dB=budget,only_switch_budget_each_dB=budget/stages,only_transition_budget_each_dB=budget/(2*(stages-1)),only_propagation_worst_path_dB_per_cm=budget/(maxL/1e7),illustrative_switch_loss_dB=ls,illustrative_transition_loss_dB=lv,illustrative_propagation_dB_cm=ap,min_route_loss_dB=minloss,max_route_loss_dB=maxloss,optimistic_log10_all_survival=-minloss*B*n/10,conservative_log10_all_survival=-maxloss*B*n/10)
# Alternative fixed-output, disjoint reserve groups. Concavity gives exact
# optimum for every total integer candidate count under independent readiness.
N=B*n; fail=1-q*s; target_A=.995
base=1
while N*math.log1p(-fail**(base+1))<math.log(target_A):base+=1
k=math.ceil((math.log(target_A)-N*math.log1p(-fail**base))/(math.log1p(-fail**(base+1))-math.log1p(-fail**base)))
k=max(0,k)
def group_A(k,m):return math.exp((N-k)*math.log1p(-fail**m)+k*math.log1p(-fail**(m+1)))
AA=group_A(k,base); assert AA>=target_A and group_A(k-1,base)<target_A
D=math.ceil(math.log2(base+1));total_candidates=N*base+k
budget_group=-10*math.log10(math.exp(math.log(target/AA)/N))
A4=group_A(N,3);budget4=-10*math.log10(math.exp(math.log(target/A4)/N))
out['fixed_output_groups']=dict(availability_target=target_A,base_group_size=base,larger_group_count=k,smaller_group_count=N-k,total_candidates=total_candidates,group_availability=AA,previous_candidate_availability=group_A(k-1,base),switch_count=total_candidates-N,max_depth=D,postflag_budget_dB=budget_group,only_switch_budget_per_stage_dB=budget_group/D,uniform_four_availability=A4,uniform_four_candidates=4*N,uniform_four_switches=3*N,uniform_four_only_switch_budget_per_stage_dB=budget4/2,scope='independent readiness, zero false positives, fixed disjoint group per output and ideal switch-tree class')
(P/'r09_local_checks.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
