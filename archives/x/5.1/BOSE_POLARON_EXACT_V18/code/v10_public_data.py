"""Reanalysis of CC-BY-4.0 Cambridge processed measurement data DOI 10.17863/CAM.116754.
All public spectra/coherence curves parsed; weak lines and selected near-unitarity
interferometry curves fitted with explicitly chosen phenomenological models.
This is not raw shot-level analysis, nor validation of a Gaussian micro-Hamiltonian.
"""
from pathlib import Path
import io,zipfile,hashlib,json,csv
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
root=Path(__file__).resolve().parents[1]; path=root/'data/CAM.116754_PublicDataSummary.zip'
z=zipfile.ZipFile(path); assert z.testzip() is None
sha=hashlib.sha256(path.read_bytes()).hexdigest(); assert sha=='967194400f055412d2826c03ede1f22099c9b4dbdb576eed730b066199cc9362'
base='PublicDataSummary/Data/'
def read(n):return pd.read_csv(io.BytesIO(z.read(n)),sep='\t')
files=[n for n in z.namelist() if n.startswith(base)]
spectra=[n for n in files if '/Spectrum_' in n and n.endswith('.txt')]; coher=[n for n in files if '/CoherenceCurve_' in n and n.endswith('.txt')]
assert len(spectra)==268 and len(coher)==38
assert all(read(n).shape[1]==4 for n in spectra) and all(read(n).shape[1]==6 for n in coher)
def gaussian(x,c,w,a,b):return b+a*np.exp(-np.log(2)*((x-c)/w)**2)
fits=[]; fails=[]; overview_rows=0
for res in ('526','445'):
 tab=read(base+f'Spectroscopy/SpectroscopyBres{res}G_OverviewTable.txt'); overview_rows+=len(tab)
 for _,row in tab.iterrows():
  inv=float(row['1/(k_na)']); sid=int(row['Series#'])
  if abs(inv)<2:continue
  n=base+f'Spectroscopy/Spectrum_Bres{res}G_S{sid}.txt'
  try:
   d=read(n).to_numpy(float); x=d[:,1]; y=d[:,2]; dy=d[:,3]; good=np.isfinite(x+y+dy)&(dy>0);x,y,dy=x[good],y[good],dy[good]
   # Independently chosen full-window Gaussian+constant baseline. No molecular subtraction.
   c0=x[np.argmax(y)]; width=max(0.015, min(0.4,np.ptp(x)/10)); a0=max(.01,y.max()-np.median(y)); b0=np.clip(np.median(y),-.2,.3)
   popt,pcov=curve_fit(gaussian,x,y,p0=[c0,width,a0,b0],sigma=dy,absolute_sigma=True,bounds=([x.min(),1e-5,0,-.3],[x.max(),max(np.ptp(x),.1),2,.5]),maxfev=5000)
   c,w,a,b=popt; se=np.sqrt(np.diag(pcov)); chi2=float(np.sum(((y-gaussian(x,*popt))/dy)**2)); dof=len(x)-4
   f=float(np.median(d[np.abs(d[:,1])>1e-10,0]/d[np.abs(d[:,1])>1e-10,1])); t_rf=float(row['t_rf(us)']); inst=2.78/(t_rf*2*np.pi*f/1000)
   corr=np.sqrt(max(0,w*w-inst*inst)); center_arch=float(row['p1:E_p/E_n']); width_arch=float(row['p1:hbarGamma/E_n'])
   fits.append(dict(res=int(res),series=sid,inv=inv,kn_a=1/inv,points=len(x),center=float(c),center_se=float(se[0]),raw_hwhm=float(w),raw_hwhm_se=float(se[1]),pulse_hwhm=float(inst),quadrature_hwhm=float(corr),arch_center=center_arch,arch_hwhm=width_arch,chi2_dof=chi2/dof))
  except Exception as e:fails.append(dict(res=res,series=sid,error=str(e)))
# WLS through origin with reported fit error; conditional independent errors, no density errors.
def slope(rows,key,err):
 x=np.array([r['kn_a'] for r in rows]); y=np.array([r[key] for r in rows]); s=np.array([r[err] for r in rows]); m=(s>0)&np.isfinite(s)&np.isfinite(x+y); x,y,s=x[m],y[m],s[m]; v=1/s**2; k=np.sum(v*x*y)/np.sum(v*x*x); se=1/np.sqrt(np.sum(v*x*x)); chis=np.sum(v*(y-k*x)**2); return dict(n=len(x),slope=float(k),conditional_se=float(se),chi2_dof=float(chis/max(1,len(x)-1)),scaled_se=float(se*np.sqrt(max(1,chis/max(1,len(x)-1)))))
weak=[]
for cutoff in (2,4):
 rows=[r for r in fits if abs(r['inv'])>=cutoff and r['chi2_dof']<=5 and r['center_se']>0 and np.isfinite(r['center_se'])]
 weak.append(dict(min_abs_inverse=cutoff,chi2_dof_max=5,fit=slope(rows,'center','center_se'),median_abs_center_delta=float(np.median([abs(r['center']-r['arch_center']) for r in rows]))))
# Descriptive Ramsey decay and phase for 3 predeclared unitarity series, t/t_n in [1,3].
ramsey=[]
for sid in (3,10,11):
 n=next(n for n in coher if f'CoherenceCurve_S{sid}_' in n); d=read(n).apply(pd.to_numeric,errors='coerce').to_numpy(float); sel=(d[:,1]>=1)&(d[:,1]<=3)&(d[:,3]>0)&(d[:,5]>0);t=d[sel,1];y=d[sel,2];dy=d[sel,3]; phase=np.pi*d[sel,4]; pe=np.pi*d[sel,5]
 fun=lambda t,A,G:A*np.exp(-G*t)
 pp,pc=curve_fit(fun,t,y,p0=[1.,.5],sigma=dy,absolute_sigma=True,bounds=([0,0],[3,10])); mat=np.stack((np.ones_like(t),t),axis=1); cov=np.linalg.inv(mat.T@((1/pe**2)[:,None]*mat)); coeff=cov@(mat.T@(phase/pe**2))
 ramsey.append(dict(series=sid,file=n,points=len(t),amplitude=float(pp[0]),decay=float(pp[1]),decay_se=float(np.sqrt(pc[1,1])),decay_chi2_dof=float(np.sum(((y-fun(t,*pp))/dy)**2)/max(1,len(t)-2)),phase_slope=float(coeff[1]),phase_slope_se=float(np.sqrt(cov[1,1]))))
result=dict(source='10.17863/CAM.116754',sha256=sha,source_bytes=path.stat().st_size,public_spectra=len(spectra),public_coherence_curves=len(coher),overview_rows=overview_rows,spectral_measurement_rows=sum(len(read(n)) for n in spectra),coherence_measurement_rows=sum(len(read(n)) for n in coher),weak_success=len(fits),weak_failures=fails,mean_field_slope=4/(3*np.pi),weak_fits=weak,ramsey=ramsey)
out=root/'verification/v10'; (out/'PUBLIC_DATA_ANALYSIS.json').write_text(json.dumps(result,indent=2)+'\n'); pd.DataFrame(fits).to_csv(out/'PUBLIC_WEAK_LINE_FITS.csv',index=False);print(json.dumps(result,indent=2))
