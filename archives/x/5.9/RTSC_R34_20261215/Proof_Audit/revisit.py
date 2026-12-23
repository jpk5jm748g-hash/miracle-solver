"""Numerical reproduction at fixed parameters. Never modifies the original source tree."""
from pathlib import Path
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import sys, json, platform
sys.dont_write_bytecode = True
src=next(Path(__file__).resolve().parent.parent.rglob('R34_Original_Research_Files'))/'src'
sys.path.insert(0,str(src))
import numpy as np,scipy
import r21_fast_free_energy as f, r21_linear_tc as l, r26_transverse_3d as t
np.random.seed(300)
res={'environment':dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),threads=1),
     'R21':f.test(96),'R21_linear':l.leading(64,300)}
data=json.loads((src.parent/'results'/'r21_free_energy.json').read_text())['data'][-1]
assert data['N']==96
dif={key:float(abs(data[key]-val)) for key,val in res['R21'].items() if isinstance(val,(float,int))}
res['R21_absolute_differences_in_numeric_scalars']=dif
for key in ('full_V_pairing_Delta_min_eV','full_V_pairing_Delta_max_eV','condensation_free_energy_difference_per_cell_eV','mu_SC_eV'):
    assert dif[key]<1e-9
print('R21 checked',flush=True)
a=.00875
r=[t.evaluate(h,2,48) for h in (0.,a)]
res['R26_M2']=r
res['R26_secant']=2*(r[1]['F_low_eV']-r[0]['F_low_eV'])/a**2
res['R26_abs_secant_difference_rounded']=abs(res['R26_secant']-20.16940705)
assert res['R26_abs_secant_difference_rounded']<1e-5
print(json.dumps(res,indent=2))
