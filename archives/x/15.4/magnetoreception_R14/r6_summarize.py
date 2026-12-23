"""Combine fixed pilot and independent additional samples; no pooled fixed-N CI claim."""
import json, numpy as np
from pathlib import Path
from r6_trajectories import summarize,KS,KMIN
ROOT=Path(__file__).resolve().parent
p=np.loadtxt(ROOT/'r6_full_pilot.csv',delimiter=',',skiprows=1);a=np.loadtxt(ROOT/'r6_full_trajectories.csv',delimiter=',',skiprows=1)
assert len(p)==128 and len(a)==384 and len(set(p[:,0])&set(a[:,0]))==0
both=np.concatenate([p,a]);d=summarize(both);d.pop('hoeffding_95');d.pop('hoeffding_radius');d['inference']='Pooled descriptive only; sample size extended after pilot; independent holdout CI conditional on pilot.'
red=json.load(open(ROOT/'r6_reduced_trajectories.json'));pilot=json.load(open(ROOT/'r6_full_pilot.json'));hold=json.load(open(ROOT/'r6_full_trajectories.json'))
ref=json.load(open(ROOT/'r5_local.json'));r=[v for v in ref['records'] if v['local'] and v['switch'] and v['theta'] in [0,90]];truth=r[1]['s']-r[0]['s'];assert red['hoeffding_95'][0]<=truth<=red['hoeffding_95'][1]
B=max(KS)/KMIN
N05=8*B**2*np.log(40)/(3.811789273628907e-4)**2
N06=8*B**2*np.log(40)/(7.7986486174908e-5)**2
info={'pilot':pilot,'holdout':hold,'pooled':d,'reduced':red,'reduced_reference_contrast':truth,'samples_for_half_R5_static_contrast':float(np.ceil(N05)),'samples_for_half_R5_dynamic_contrast':float(np.ceil(N06))}
(ROOT/'r6_combined.json').write_text(json.dumps(info,indent=2)+'\n')
# compile-time table generated from exact retained numeric files.
lines=[r'\begin{table}[ht]\centering\small',r'\caption{Paired stochastic trajectory estimates, in probability fractions (not percentages). SE is descriptive; confidence limits are Hoeffding bounds for ideal independent draws and exact evolution.}\label{tab:r6traj}',r'\begin{tabular}{lrrrr}\toprule',r'Run & $N$ & $\widehat\Phi_\parallel$ & $\widehat\Phi_\perp$ & $\widehat\Delta$\\\midrule']
for k,v in [('Full pilot',pilot),('Full holdout',hold),('Full pooled',d),('Reduced',red)]: lines.append(f'{k}&{v["N"]}&{v["parallel"]:.8f}&{v["transverse"]:.8f}&{v["contrast"]:+.8f}'+r'\\')
lines.extend([r'\bottomrule\end{tabular}',r'\par\smallskip',r'\begin{tabular}{lrr}\toprule',r'Run & Descriptive paired SE & 95\% Hoeffding interval\\\midrule'])
for k,v in [('Full pilot',pilot),('Full holdout',hold),('Full pooled',d),('Reduced',red)]:
 ci=v.get('hoeffding_95'); interval=f'[{ci[0]:.6f}, {ci[1]:.6f}]' if ci else 'not asserted'
 lines.append(f'{k}&{v["contrast_SE"]:.8f}&{interval}'+r'\\')
lines.extend([r'\bottomrule\end{tabular}',r'\end{table}']);(ROOT/'r6_numerical_table.tex').write_text('\n'.join(lines)+'\n');print(json.dumps(info,indent=2))
