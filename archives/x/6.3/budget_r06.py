#!/usr/bin/env python3
"""Exact model-level precision budget, no fitted experimental offset."""
import json
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal,localcontext
from gaussian_helium import PI
from observables_r03 import outward

def d(x,n=15):
    with localcontext() as c:
        c.prec=n;return str(Decimal(x.numerator)/Decimal(x.denominator))

def run():
    sec=json.loads(Path('sector_r06_results.json').read_text());a=json.loads(Path('he_r04_30_1_finite.json').read_text());b=F(sec[1]['beta']);e=F(a['rayleigh']);v=F(a['variance_upper']);L=e-v/(b-e);U=e;M=F(a['mass']);th=-2*M/(M+1);conv=2*F('3289841960250000')/10**6;diff=F('0.4772');alpha=F('0.0072973525643');goal=diff/conv
    EL=F(outward(L,U)[0]);EU=F(outward(L,U)[1]);
    obs=json.loads(Path('observables_r06_results.json').read_text()) if Path('observables_r06_results.json').exists() else None
    AS=F(obs['AS_error_upper']) if obs else F(json.loads(Path('odd_rellich_r06_he_r04_26_1_finite.json').read_text())['AS_error_upper']);as_freq=conv*alpha**3*F(7,6)/PI[0]*AS
    ans={'energy_exact_outward':outward(L,U),'width_outward_Ha':d(EU-EL),'width_exact_certificate_Ha':d(U-L),'width_outward_MHz':d((EU-EL)*conv),'width_exact_certificate_MHz':d((U-L)*conv),'NR_ionization_Ha':outward(th-U,th-L),'NR_ionization_MHz':outward((th-U)*conv,(th-L)*conv),'discrepancy_Ha':d(goal),'width_ratio_outward':d((EU-EL)*conv/diff),'required_variance_for_discrepancy_width_Ha2':d(goal*(b-e)),'variance_upper_Ha2':d(v),'AS_selected_malpha5_error_radius_MHz_upper':d(as_freq),'AS_error_source':obs['source'] if obs else 'he_r04_26_1_finite.json','alpha_power_scales_MHz':{str(n):d(conv*alpha**(n-2)) for n in [4,5,6,7,8,9]},'scope':'rounded mass and constants; all missing radiative and nuclear terms excluded from NR ionization; order scales are dimensional reference values, not bounds on coefficients'}
    Path('budget_r06_results.json').write_text(json.dumps(ans,indent=2)+'\n');print(json.dumps(ans,indent=2),flush=True)
if __name__=='__main__':run()
