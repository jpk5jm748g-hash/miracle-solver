"""New unbiased-near-zero-bias passive 3JJ one-port terminal capture certificate.
Uses R01 Taylor algebra and R04 tube theorem with optimized exponential parameter.
Numerical search selected parameters; certificate uses exact decimal values only.
"""
import json
from pathlib import Path
import certify as base
from mpmath import iv
iv.dps=50; I=iv.mpf; b=I('.014'); k=I('1.84'); beta=I('.5'); base.b=b; base.k=k; base.beta=beta
p0=iv.atan2(b,iv.sqrt(1-b*b));q=p0+2*iv.pi
h=I('.005');rho=I('1.2');N=3;steps=780;drive=96;order=12
# G=I+kD, beta velocity norm; exact global squared-norm growth <= sqrt(1+4beta)/beta-1/beta <1.466.
mu=I('.733'); assert ((iv.sqrt(1+4*beta)-1)/(2*beta)).b<mu.a
def weighted(e):return iv.sqrt(sum(x**2 for x in e[:3])+k*sum((e[j+1]-e[j])**2 for j in range(2))+beta*sum(x**2 for x in e[3:])).b
center=[p0.mid]*3+[I(0)]*3;r=weighted([p0-c for c in center[:3]]+[I(0)]*3)
K=I(0);A=I(0);Blow=I(0); vmax=I(0);pmax=I(0)
for j in range(steps):
 u=[I('38.22') if j<drive else I(0),I(0),I(0)]
 box=[z+I(['-.25','.25']) for z in center[:3]]+[z+I(['-.8','.8']) for z in center[3:]]
 enclosure=[z+I([0,1])*h*f for z,f in zip(center,base.field(box,u))]
 assert all(z.a>w.a and z.b<w.b for z,w in zip(enclosure,box)),j
 rr=(iv.exp(mu*h)*r).b
 ph=[z+I([-1,1])*rr for z in enclosure[:3]]; vel=[z+I([-1,1])*rr/iv.sqrt(beta) for z in enclosure[3:]]
 vmax=max(vmax,max(abs(z).b for z in vel));pmax=max(pmax,max(abs(z).b for z in ph))
 delta=(1-min(iv.cos(z+I([-1,1])*rho).a for z in ph)).b
 rate=((iv.sqrt(1+beta*delta**2)-1)/beta).b
 # Exact integral for piecewise constant upper exponent, not (K+h)*exp(a*h).
 add=h if rate==0 else (iv.exp(rate*h)-1)/rate
 K=(K*iv.exp(rate*h)+add).b;A=(A+rate*h).b;Blow=(Blow+h*iv.exp(-A)).a
 coeff=base.coeff(center,u,order);rem=base.coeff(box,u,order+1)[-1]
 end=[sum((coeff[n][i]*h**n for n in range(order+1)),I(0))+rem[i]*h**(order+1) for i in range(6)]
 new=[z.mid for z in end];r=(iv.exp(mu*h)*r+weighted([z-c for z,c in zip(end,new)])).b;center=new
 if j==drive-1: pulse_end=[z+I([-1,1])*r for z in center[:3]]
p=[x+I([-1,1])*r for x in center[:3]];v=[x+I([-1,1])*r/iv.sqrt(beta) for x in center[3:]]
H=beta/2*sum(x**2 for x in v)+sum(iv.cos(q)-iv.cos(x)-b*(x-q) for x in p)+k/2*sum((p[j+1]-p[j])**2 for j in range(2))
B=2*(iv.sqrt(1-b*b)-b*iv.atan2(iv.sqrt(1-b*b),b))
D=[p[0]-p[1],2*p[1]-p[0]-p[2],p[2]-p[1]]
g=[iv.sin(p[j])-b+k*D[j] for j in range(3)]
grad=iv.sqrt(sum(z**2 for z in g)+beta*sum(z**2 for z in v))
terminal=H+grad*rho+rho**2/2
assert terminal.b<B.a and all((z-rho).a>(iv.pi-p0).b and (z+rho).b<(3*iv.pi-p0).a for z in p)
a=I('6.62607015e-34')/(4*iv.pi*I('1.602176634e-19'));kb=I('1.380649e-23');T=I('4.2');Ic=I('.0017');th=kb*T/(a*Ic)
# Free exponential parameter fixed to .955, avoids relying on optimized transcendental equality.
z=rho**2/(8*th*K);eta=I('.955');logp=-eta*z-I('1.5')*iv.ln(1-eta);bound=iv.exp(logp)
print('K',K,'H',H,'terminal',terminal,'B',B,'r',r,'vmax',vmax,'failure upper',bound,flush=True)
assert bound.b<I('1e-12').a
# Uniform small initial error, exact same tube, conservative lower integral.
initial=I('.01');uniform_bound=bound*iv.exp(eta*initial**2/(8*th*Blow*(1-eta)));assert uniform_bound.b<I('1e-12').a
# Illustrative 2 mV peak voltage cap on no-exit event; not actual process voltage qualification.
Vc=I('.00008');L=a/(k*Ic);C=beta*a*Ic/(Vc*Vc);R=Vc/Ic;Vpeak=Vc*(vmax+rho/iv.sqrt(beta));t=steps*h*a/Vc
assert L.a>I('1e-13').b and Vpeak.b<I('.002').a
# Source work and dissipation at exact finite capture endpoint.
EJ=a*Ic
Uend=beta/2*sum(z**2 for z in v)+sum(1-iv.cos(z) for z in p)+k/2*sum((p[j+1]-p[j])**2 for j in range(2))
Ustart=3*(1-iv.cos(p0));work=EJ*(b*sum(z-p0 for z in p)+I('38.22')*(pulse_end[0]-p0))
heat=work-EJ*(Uend-Ustart);assert heat.a>0
# Fixed eta and outward K define a sufficient current threshold, not an optimal true BER.
Imin=8*kb*T*K*(iv.ln(I('1e12'))-I('1.5')*iv.ln(1-eta))/(a*rho**2*eta)
Imax=a/(k*I('1e-13'));Vcmax=I('.002')/(vmax+rho/iv.sqrt(beta));Cmin=beta*a*Imin/Vcmax**2
assert Imin.b<Ic.a and Ic.b<Imax.a
out={'scope' :'Alternate one-port classical thermal model, exact initial equilibrium, terminal capture; not same 100uA design, not loaded or repeated, not manufacture-qualified','params':{'b':'.014','k':'1.84','beta':'.5','input_normalized':'38.22','duration_normalized':'.48','terminal_normalized':'3.9','Ic_A':'.0017','Vc_V':'.00008','T_K':'4.2','rho':'1.2','eta':'.955'},'steps':steps,'step':'.005','Taylor_order':order,'weighted_radius':str(r),'K_upper':str(K),'A_upper':str(A),'nominal_energy':str(H),'terminal_energy_upper':str(terminal.b),'barrier':str(B),'nominal_vmax':str(vmax),'failure_probability_upper':str(bound),'initial_radius':str(initial),'B_integral_lower':str(Blow),'uniform_initial_failure_upper':str(uniform_bound),'L_H':str(L),'C_F':str(C),'R_ohm':str(R),'peak_V_bound_on_success_tube':str(Vpeak),'input_peak_A':str((I('38.22')+b)*Ic),'capture_duration_s':str(t),'terminal_p':[str(z) for z in p],'terminal_v':[str(z) for z in v], 'pulse_end_p':[str(z) for z in pulse_end], 'nominal_source_work_J':str(work), 'nominal_heat_J':str(heat), 'nominal_Carnot_wall_heat_contribution_J':str(heat*300/T), 'fixed_eta_current_threshold_A':str(Imin), 'inductance_cap_current_A':str(Imax), 'voltage_cap_Vc_max_V':str(Vcmax), 'minimum_C_F_in_certificate_scaling_class':str(Cmin)}
(Path(__file__).resolve().parents[1]/'data'/'r06_oneport_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS: direct deterministic probability certificate, alternate one-port line')
