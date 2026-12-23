import numpy as np,json
from pathlib import Path
import r07_coupled as c
import r07_transport as tr
m=c.Model('r07_kernel_12_a1.npz');_,base,R,_=m.heat(np.full(m.shape,80.));d=tr.cascade(m.shape,R.ravel(),1.,4000000,7207);H0=base['heat_W']-c.xi*base['escape_fluorescence_W'];d['net_W_CP95']=[(1-c.xi)*c.f*base['active_W']*u-base['active_W']-base['background_W']-H0 for u in d['CP95']];d.update(T_K=80.,alpha=1.,shape=m.shape,seed=7207);Path('r07_more.json').write_text(json.dumps(d,indent=2)+'\n');print(d)
