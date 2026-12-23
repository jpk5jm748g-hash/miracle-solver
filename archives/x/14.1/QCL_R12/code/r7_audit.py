"""Independent audit of old neutrality and qualification sample counts."""
import json,math
from fractions import Fraction as F
import numpy as np
from r6_response import Model
from r3 import D,CFG

def trials(M,p=F(1,100),alpha=F(1,20)):
 m=1
 while M*(1-p)**m>alpha:m+=1
 assert M*(1-p)**m<=alpha<M*(1-p)**(m-1)
 return m
if __name__=='__main__':
 m=Model(nq=12,div=16,T=150.);st=m.stat();trace=float(np.trace(st['rho']).real);d=float(m.don.sum());v=float(CFG['THz']['field']*sum(CFG['THz']['th']));
 out=dict(legacy_150K=dict(trace_rho=trace,donor_weight=d,neutrality_defect=trace-d,mu_drop_eV=m.muL-m.muR,period_drop_eV=v),qualification=[dict(candidate_count=M,trials=trials(M)) for M in [1,2,12,27,100,2112]])
 (D/'r7_audit.json').write_text(json.dumps(out,indent=2));print(out)
