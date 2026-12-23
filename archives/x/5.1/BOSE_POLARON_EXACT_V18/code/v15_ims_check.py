from fractions import Fraction as F
from pathlib import Path
import json
r=10000; p=F('3.141592653589794');lam=F('1.34027255'); e=F('0.00017812'); x=F(r*r,2)
# e^x >= x^2/2; pi upper also checked in v15_capacity_bounds.py
ims=p*p/(2*r*r); tail=2*lam/(x*x)
assert ims<F('0.00000004935') and ims+tail<e
out={'R':r,'domain':'B_(2R) x B_(2R)','IMS_upper_exact':str(ims),'IMS_upper_display':float(ims),'exterior_negative_magnitude_upper':str(tail),'binding_upper_magnitude':str(e),'check':'PASS','scope':'localization error only; interior eigenvalue not computed'}
root=Path(__file__).resolve().parents[1];(root/'verification/v15/IMS_CHECK.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
