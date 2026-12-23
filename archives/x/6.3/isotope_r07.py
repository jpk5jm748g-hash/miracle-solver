#!/usr/bin/env python3
"""Independent finite-mass He-3 point-nucleus continuum certificate; isotope ledger."""
import json,sys,time
from fractions import Fraction as F
from pathlib import Path
from observables_r03 import outward
import helium_r04 as r
import hylleraas_cert as h

def run(deg=22):
 o=json.loads(Path('observables_r06_results.json').read_text());L4,U4=map(F,o['energy_interval']);mlo,mhi=map(F,o['current_norm_squared']);M4=F('7294.29954171');M3=F('5495.88527984');dt=1/M3-1/M4;beta=F(o['beta']);z=F(1);conv=2*F('3289841960250000')/10**6
 path=Path(f'he_r07_{deg}_triplet_helion.json');target=float((L4+U4)/2+dt*(mlo+mhi)/4)
 if path.exists():
  a=json.loads(path.read_text());ex,co=a['exponents'],a['coefficients']
 else:
  t=time.monotonic();ex,co,n,obj,cond=r.propose(deg,1,z,M3,target);print('proposal',n,obj,cond,'seconds',time.monotonic()-t,flush=True)
  a={'degree':deg,'parity':1,'zeta':str(z),'mass':str(M3),'basis_size':n,'objective':obj,'overlap_condition':cond,'beta':str(beta),'exponents':ex,'coefficients':co};Path(str(path)+'.proposal').write_text(json.dumps(a))
 e,var,L3=r.certify(ex,co,M3,z,beta);U3=e;a.update({'rayleigh':str(e),'variance_upper':str(var),'lower':str(h.floor12(L3)),'upper':str(h.ceil12(U3))});path.write_text(json.dumps(a,indent=2)+'\n');Path(str(path)+'.proposal').unlink(missing_ok=True)
 # Both Hamiltonians are the same exchange-odd L=0 model at stated inverse masses.
 th4=-2*M4/(M4+1);th3=-2*M3/(M3+1)
 # ionization isotope difference I4-I3 = th4-th3 + E3-E4.
 direct=(L3-U4,U3-L4)
 # Rayleigh at exact He-4 state bounds the upper difference; monotonicity gives lower zero.
 de=(max(F(0),direct[0]),min(direct[1],dt*mhi/2));assert de[0]<=de[1]
 # For all positive inverse masses, E(t) in [-5/2,0), virial <T_M>=-E.
 # B= P^2/2 <= 2T <=2T_M; hence 0<=dE/dt<=5.  Ionic threshold derivative <=2.
 # I(t)=E_ion-E(t) slope in [-5,2], so |delta I|<=5|delta t|.
 dm3=F('0.00000016');dm4=F('0.00000017');mass_sensitivity=5*(dm3/(M3*(M3-dm3))+dm4/(M4*(M4-dm4)))*conv
 result={'mass_3':str(M3),'mass_4':str(M4),'beta':str(beta),'source':str(path),'E3_Ha':outward(L3,U3),'E4_Ha':outward(L4,U4),'energy_difference_Ha':outward(*de),'I4_minus_I3_MHz':outward((th4-th3+de[0])*conv,(th4-th3+de[1])*conv),'mass_one_standard_uncertainty_box_MHz_sensitivity_upper':str(h.ceil12(mass_sensitivity)),'scope':'point-Coulomb spin-free NR energies and rounded input masses; not total physical isotope shift or confidence interval'}
 print(result,flush=True);Path('isotope_r07_results.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 22)
