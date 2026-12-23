#!/usr/bin/env python3
"""Independent matrix-element, invariant and output checks (floating except interval checker)."""
from polyatomic import *
from ecg import prim,params

def main():
 rng=np.random.default_rng(31);g=np.array([[0,0,-R0/2],[0,0,R0/2]]);p=pool(31,48)[:48];A,b=params(p,R0);C,d=params(p[::-1],R0);B=np.zeros((len(p),2,3));B[:,:,2]=b;E=np.zeros_like(B);E[:,:,2]=d;s,h,z=prim(A,b,C,d,R0);ss,hh=prim3(A,B,C,E,g);assert max(abs(s-ss))<1e-12 and max(abs(h-hh))<1e-11
 g3=geom(1.65,np.sqrt(3)*1.65/2);p3=candidates(2)[:32];s3,h3=raw3(p3,p3,g3);Q,_=np.linalg.qr(rng.normal(size=(3,3)));s4,h4=raw3(p3,p3,g3@Q+np.array([2.,-.3,1.5]));assert np.max(abs(s3-s4))<1e-11 and np.max(abs(h3-h4))<1e-10
 h3res=json.loads((D/'h3_results.json').read_text());n=json.loads((D/'nonad_refine_results.json').read_text());f=json.loads((D/'field_results.json').read_text());e=json.loads((D/'energy_actuator_results.json').read_text());esc=json.loads((D/'escape_results.json').read_text());assert all(x['variational_check'] for x in n['runs']);assert max(x['energy_ledger_error_eV'] for x in e['runs'])<1e-9;assert max(x['ledger_discrepancy'] for x in esc)<1e-9
 out=dict(two_center_overlap_max=float(max(abs(s-ss))),two_center_H_max_Eh=float(max(abs(h-hh))),rigid_motion_overlap_max=float(np.max(abs(s3-s4))),rigid_motion_H_max_Eh=float(np.max(abs(h3-h4))),all_finite_model_variational_checks=True,energy_ledger_max_eV=max(x['energy_ledger_error_eV'] for x in e['runs']),absorber_ledger_max=max(x['ledger_discrepancy'] for x in esc),interval_result_present=(D/'interval_ritz_results.json').exists());(D/'v3_checks.json').write_text(json.dumps(out,indent=2));print(out)
if __name__=='__main__':main()
