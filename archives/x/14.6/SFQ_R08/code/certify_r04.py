"""R04 interval tube bound for exact continuous-time classical one-port RCSJ.
Proof in manuscript. Outward interval arithmetic; no stochastic simulation.
"""
import json
from pathlib import Path
from certify import I,iv,p0,y0,field,coeff,norm_bound,mid,upper,b,k,beta
iv.dps=48
ROOT=Path(__file__).resolve().parents[1]
h=I('.025'); N=3; order=12
rhos=[I(s) for s in ['.15','.25','.35','.45','.55','.65','.75','.85','.95','1.0']]
center=[mid(x) for x in y0]; r=norm_bound([x-c for x,c in zip(y0,center)])
K=[I(0) for rho in rhos]; A=[I(0) for rho in rhos]
for step in range(680):
    u=[I('2.3') if step<80 else I(0),I(0),I(0)]
    box=[x+I(['-.25','.25']) for x in center[:N]]+[x+I(['-.6','.6']) for x in center[N:]]
    enclosure=[x+I([0,1])*h*d for x,d in zip(center,field(box,u))]
    assert all(z.a>w.a and z.b<w.b for z,w in zip(enclosure,box)),step
    rr=upper(iv.exp(h)*r)
    phase=[z+I([-1,1])*rr for z in enclosure[:N]]
    for i,rho in enumerate(rhos):
        c=min(iv.cos(z+I([-1,1])*rho).a for z in phase)
        delta=upper(1-c)
        rate=upper((iv.sqrt(1+beta*delta**2)-1)/beta)
        K[i]=upper((K[i]+h)*iv.exp(rate*h));A[i]=upper(A[i]+rate*h)
    p=coeff(center,u,order);rem=coeff(box,u,order+1)[-1]
    end=[sum((p[n][j]*h**n for n in range(order+1)),I(0))+rem[j]*h**(order+1) for j in range(6)]
    new=[mid(x) for x in end];r=upper(iv.exp(h)*r+norm_bound([x-c for x,c in zip(end,new)]));center=new
q=p0+2*iv.pi; end=[x+I([-1,1])*r for x in center];p,v=end[:3],end[3:]
H=beta/2*sum(x**2 for x in v)+sum(iv.cos(q)-iv.cos(x)-b*(x-q) for x in p)+k/2*sum((p[j+1]-p[j])**2 for j in range(2))
B=2*(iv.sqrt(1-b*b)-b*iv.atan2(iv.sqrt(1-b*b),b))
D=[p[0]-p[1],2*p[1]-p[0]-p[2],p[2]-p[1]]
g=[iv.sin(p[j])-b+k*D[j] for j in range(3)]
grad=upper(iv.sqrt(sum(z**2 for z in g)+beta*sum(z**2 for z in v)))
alpha=I('6.62607015e-34')/(4*iv.pi*I('1.602176634e-19')); kb=I('1.380649e-23');T=I('4.2'); Vc=I('.0005'); eps=I('1e-12')
results=[]
for rho,KK,AA in zip(rhos,K,A):
    terminal=H+grad*rho+rho**2/2
    assert terminal.b<B.a and all((z-rho).a>(iv.pi-p0).b and (z+rho).b<(3*iv.pi-p0).a for z in p)
    minIc=upper(16*kb*T*KK*(iv.ln(1/eps)+I('1.5')*iv.ln(2))/(alpha*rho**2))
    Ic=upper(minIc*I('1.001')); th=kb*T/(alpha*Ic)
    logp=I('1.5')*iv.ln(2)-rho**2/(16*th*KK)
    assert logp.b<iv.ln(eps).a
    origlog=I('1.5')*iv.ln(2)-rho**2/(16*(kb*T/(alpha*I('.0001')))*KK)
    results.append(dict(rho=str(rho),A_upper=str(AA),K_upper=str(KK),terminal_H_upper=str(terminal.b),min_Ic_upper_A=str(minIc),chosen_Ic_A=str(Ic),R_ohm=str(Vc/Ic),C_F=str(beta*alpha*Ic/Vc**2),L_H=str(alpha/(k*Ic)),log10_failure_upper=str((logp/iv.ln(10)).b),original_log10_bound=str((origlog/iv.ln(10)).b)))
key=lambda v:float(v['min_Ic_upper_A'].strip('[]').split(',')[0]);best=min(results,key=key)
# Confirm selection with strict interval comparisons (all strings are degenerate intervals).
for row in results:
    if row is not best:
        assert I(best['min_Ic_upper_A'].strip('[]').split(',')[0]).b<I(row['min_Ic_upper_A'].strip('[]').split(',')[0]).a
out={'theta_original':str(kb*T/(alpha*I('.0001'))),'nominal_radius':str(r),'nominal_H':str(H),'barrier':str(B),'candidates':results,'best':best}
(ROOT/'data/r04_tube_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
