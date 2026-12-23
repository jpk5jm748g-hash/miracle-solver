from pathlib import Path
import json, numpy as np
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]; a=np.loadtxt(root/'data/zhao_fig2f_v7.csv',delimiter=',',skiprows=1); f=a[:,0]; y=a[:,1]; x=(f-5074455000)/1000
# Figure-source efficiency only; column is unlabeled as percent or probability in workbook. No phase data.
def model(p):
    peak,center,width,baseline=p
    return baseline+peak/(1+4*((x-center)/width)**2)
fit=least_squares(lambda p:model(p)-y,[.2,0,240,0],bounds=([0,-300,1,-.1],[1,300,2000,.1]))
p=fit.x; r=model(p)-y; out=dict(n=len(y),peak_above_baseline_native=p[0],center_Hz=5074455000+1000*p[1],FWHM_kHz=p[2],baseline_native=p[3],RMSE_native=float(np.sqrt(np.mean(r*r))),source='Zhao et al. Zenodo 14743912 Fig 2f; printed cells from authenticated workbook, transcribed rounded 8 decimal places; not raw complex scattering; unweighted phenomenological fit; no uncertainty estimates from the source for this trace')
(root/'data/fit_fig2f_v7.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
plt.figure(figsize=(6.6,3.6));plt.plot(x,y,'o',markersize=2.5,label='Published Fig. 2f source');plt.plot(x,model(p),label='Independent Lorentzian + baseline');plt.xlabel('Detuning from 5.074455 GHz (kHz)');plt.ylabel('Efficiency (workbook units)');plt.legend(frameon=False,fontsize=8);plt.tight_layout();plt.savefig(root/'figures/zhao_efficiency_fit_v7.pdf');plt.close()
