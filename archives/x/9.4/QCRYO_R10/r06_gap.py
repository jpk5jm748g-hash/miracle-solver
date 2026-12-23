#!/usr/bin/env python3
from fractions import Fraction as F
from pathlib import Path
import json
# Uniform compact bridge gap, using inherited R04 exact bare parity ground and gap certificates.
D=F(100);a=F('.45');EJ=F('15.34756270');c=F('.8292431492647234');eb2=a*D/2;eb_upper=F('4.75');assert eb_upper**2>eb2
q=D-2*EJ-4*eb_upper;assert q>50
l=2*a*(1+c);assert l<F('1.65');x_upper=F('-15')+F('4.5');corr=8*eb2/(q-x_upper);assert F('9.2')-l-F('4.5')-corr>0
res=dict(D_GHz=100,lambda_max_GHz=.45,Q_lower_GHz=float(q),local_shift_upper_GHz=float(l),Schur_correction_upper_GHz=float(corr),full_sector_gap_lower_GHz=float(F('4.5')-l),conservative_gap_GHz=2.85,exact_schur_fraction=str(corr))
Path(__file__).with_name('r06_gap.json').write_text(json.dumps(res,indent=2));print(res)
