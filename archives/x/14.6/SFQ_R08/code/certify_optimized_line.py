"""Validated nominal endpoint for selected rectangular pulse, not thermal BER.
Reuses R01 Taylor recurrences and exact log-norm <=1.
"""
import json
from pathlib import Path
from certify import I,iv,p0,y0,field,coeff,norm_bound,mid,upper,b,k,beta
ROOT=Path(__file__).resolve().parents[1]; h=I('.025'); N=3; order=12
center=[mid(x) for x in y0]; radius=norm_bound([x-c for x,c in zip(y0,center)])
for step in range(680):
    u=[I('2.3') if step<80 else I(0),I(0),I(0)]
    box=[x+I(['-.25','.25']) for x in center[:N]]+[x+I(['-.6','.6']) for x in center[N:]]
    enclosure=[x+I([0,1])*h*d for x,d in zip(center,field(box,u))]
    assert all(z.a>w.a and z.b<w.b for z,w in zip(enclosure,box)),step
    p=coeff(center,u,order);rem=coeff(box,u,order+1)[-1]
    end=[sum((p[n][j]*h**n for n in range(order+1)),I(0))+rem[j]*h**(order+1) for j in range(6)]
    new=[mid(x) for x in end];radius=upper(iv.exp(h)*radius+norm_bound([x-c for x,c in zip(end,new)]));center=new
q=p0+2*iv.pi; y=[x+I([-1,1])*radius for x in center];p,v=y[:3],y[3:];
H=beta/2*sum(x**2 for x in v)+sum(iv.cos(q)-iv.cos(x)-b*(x-q) for x in p)+k/2*sum((p[j+1]-p[j])**2 for j in range(2));B=2*(iv.sqrt(1-b*b)-b*iv.atan2(iv.sqrt(1-b*b),b))
assert H.b<B.a and all(x.a>(iv.pi-p0).b and x.b<(3*iv.pi-p0).a for x in p)
# A certified post-capture idle bound, conditional on this deterministic endpoint energy.
# This is not a bound on preceding noisy capture.
from mpmath import iv
th=I('1.7619630694227891e-3'); logtail=(H.b-B.a)/th+I(6)*17
out=dict(status='PASS',steps=680,step='.025',drive_amplitude='2.3',drive_duration='2',terminal_s=17,radius=str(radius),phase=[str(z) for z in p],velocity=[str(z) for z in v],terminal_energy=str(H),barrier=str(B),conditional_idle_log10_upper=str((logtail/iv.ln(10)).b),scope='Deterministic exact decimal model; conditional idle bound, no noisy drive certificate.')
(ROOT/'data/optimized_line_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
