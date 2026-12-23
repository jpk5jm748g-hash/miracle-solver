"""Finite design scan. No claim of global optimum or continuous-band proof."""
import r35_external_port_fem as f
import numpy as np,json
rows=[]
for m in [.0004,.0005,.0006,.00075,.001,.0015,.002,.003,.005]:
 f.SHEAR=m
 try:
  a=f.prepare((48,24,2,2));d=f.design(a['center']);b=[f.measure(a,d,w,f.loss) for w in f.om0*np.sqrt(np.linspace(1-f.beta,1+f.beta,9))];r={'shear':m,'first_eig':float(a['eig'][0]),'design':d,'summary':f.brief(b)};rows.append(r);print('SCAN',m,d['gamma'],r['summary']['eta_min'],r['summary']['power_min_W'],flush=True);del a
 except AssertionError as e: rows.append({'shear':m,'failure':str(e)}); print('FAIL',m,str(e),flush=True)
 (f.root/'results/r35_sleeve_scan.json').write_text(json.dumps(rows,indent=2)+'\n')
