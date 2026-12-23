"""Regenerate the R6 tables and figure from the saved numerical records."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from r3 import D,F
root=D.parent
load=lambda name:json.loads((D/(name+'.json')).read_text())
mid=load('r6_midthermal');cert=load('r6_thermal_cert');resp=load('r6_response');mx=load('r6_maxwell');st=load('r6_stability');co=load('r6_coulomb');bo=load('r6_bounds')
fig,axs=plt.subplots(1,2,figsize=(9.4,3.35),layout='constrained')
for ns in [8e14,9e14]:
 r=[v for v in mid if v['ns_m2']==ns];axs[0].plot([x['T_K'] for x in r],[100*x['WPE'] for x in r],'-o',markersize=3,label=f'$n_s={ns/1e14:.0f}\\times10^{{14}}$ m$^{{-2}}$');
axs[0].set(xlabel='Lattice temperature (K)',ylabel='Isothermal chip WPE (%)');axs[0].legend(fontsize=8);axs[0].grid(alpha=.25);axs[0].axvspan(425,450,color='0.9',zorder=-1)
for tau in [10,30,50]:
 r=[x for x in mx if x['f_THz']==4.04682 and abs(x['tau_fs']-tau)<.001];axs[1].plot([x['sigma_Sm']/1e7 for x in r],[x['alpha_exact_top_bottom_cm'] for x in r],'-o',markersize=3,label=f'{tau} fs')
axs[1].set(xlabel='DC conductivity ($10^7$ S/m)',ylabel='Top/bottom modal loss (cm$^{-1}$)');axs[1].grid(alpha=.25);axs[1].legend(fontsize=8,title='Drude time')
fig.savefig(F/'r6_thermal_metal.pdf',bbox_inches='tight');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.4,3.4),layout='constrained');ax.plot(co['time_ps'],co['entropy'],marker='o',ms=2.5);ax.set(xlabel='Time (ps)',ylabel='Finite-grid entropy / $k_B$');ax.grid(alpha=.25);fig.savefig(F/'r6_collision.pdf');plt.close(fig)

def table(caption,cols,head,rows):
 return '\\begin{table}[H]\\centering\\small\n\\caption{'+caption+'}\n\\begin{tabular}{'+cols+'}\\toprule\n'+' & '.join(head)+r'\\\midrule'+'\n'+'\n'.join(' & '.join(map(str,r))+r'\\' for r in rows)+'\n\\bottomrule\\end{tabular}\\end{table}\n'
s=table('Stationary and tangent NEGF checks. Response at 18 meV is compared at a common photon energy; reported current and susceptibility are finite-projection quantities.','rrrrr',['Energy points','Residual (eV)','Current balance (A)','Im $\\chi(18$ meV$)$','DC FD rel. error'],[(r['grid'],f"${r['stationary']['defect']:.2e}$",f"${abs(r['stationary']['I_balance_A']):.2e}$",f"{next(x for x in r['response'] if x['vertex'] and abs(x['photon_eV']-.018)<1e-8)['chi_per_eV'][1]:.5f}",f"${r['finite_difference'][-1]['chi_relative_error']:.2e}$") for r in resp])
s+=table('Nonlinear finite opposite-spin Coulomb graph at 3 meV shell spacing. Integer collision invariants do not imply exact conservation of unrounded physical energy.','lr',['Quantity','Result'], [('States per spin',co['states_per_spin']),('Reversible collision channels',co['channels']),('Channels changing subband multiset',co['intersubband_channels']),('Maximum per-channel rate (ps$^{-1}$)',f"{co['rate_max_ps']:.6f}"),('Median per-channel rate (ps$^{-1}$)',f"{co['rate_median_ps']:.6f}"),('Largest actual resonance mismatch (meV)',f"{1e3*co['max_rounded_event_physical_mismatch_eV']:.6f}"),('Exact integer invariant matrix defect','0'),('Numerical invariant drift (integer-scaled units)',f"${co['integration_invariant_defect']:.2e}$"),('Entropy identity residual (ps$^{-1}$)',f"${co['entropy_identity_error']:.2e}$"),('Two integration tolerances: maximum difference',f"${co['solver_tolerance_comparison']:.2e}$")])
s+='\\begin{figure}[H]\\centering\\includegraphics[width=.72\\linewidth]{figures/r6_collision.pdf}\\caption{Numerically integrated nonlinear collision graph; entropy increases without violating the integer invariants. No reservoir or laser is present in this collision-only test.}\\end{figure}\n'
s+=table('Exact local electron--photon--thermal stability tests. The slowest eigenvalue is a numerical diagnostic; exact positive LDL pivots of both Lyapunov matrices certify stability.','rrrrr',['$T_*$ (K)','$R_A$ ($10^{-7}$ m$^2$K/W)','WPE (\\%)','$J$ (kA/cm$^2$)','Max Re eigenvalue (ps$^{-1}$)'],[(r['T_K'],f"{1e7*r['R_area']:.6f}",f"{100*r['WPE']:.5f}",f"{r['J_kAcm2']:.5f}",f"${r['max_eigen_real_per_ps']:.3e}$") for r in st if r['within_thermal_range']])
s+=table('Temperature continuation for two sheet densities. Fixed wavelength, finite secular transport. Boldface is deliberately avoided: these are not measured device records.','rrrrr',['$T$ (K)','$\\eta_{8}$ (\\%)','$J_{8}$','$\\eta_{9}$ (\\%)','$J_{9}$'],[(T,*[f"{100*r['WPE']:.4f}" if k=='WPE' else f"{r['J_kAcm2']:.4f}" for ns in [8e14,9e14] for k in ['WPE','J'] for r in [next(x for x in mid if x['T_K']==T and x['ns_m2']==ns)]]) for T in range(250,451,25)])
s+='\\noindent The density subscripts denote $8$ and $9\\times10^{14}$ m$^{-2}$ respectively. Current is in kA/cm$^2$. The 250 K high-density point exceeds the current limit; both 425 K and 450 K branches are dark.\n'
s+=table('Exact piecewise-affine thermal certificate, rounded presentation. $R_{\rm max}$ is the largest resistance allowing a qualified root at the specified sink; lower endpoints must also be checked.','rrrrr',['$n_s$ ($10^{14}$ m$^{-2}$)','Qualified $T$ (K)','$R_{\\max}(250)$','$R_{\\max}(275)$','$R_{\\max}(300)$'],[(f"{r['ns']/1e14:.0f}",f"{r['T_interval'][0]}--{r['T_interval'][1]}",*[f"{s['R_max']*1e8:.5f}" for s in r['sinks']]) for r in cert])
s+='\\noindent Resistance columns use $10^{-8}$ m$^2$K/W. The previous illustrative full resistance interval is not feasible for either density at any allowed sink.\n'
s+=table('Continuous sink-temperature optimum over 250--300 K with the improved illustrative resistance box $[2,5]\\times10^{-8}$ m$^2$K/W. Endpoint ratios are exact for the rationalized surrogate.','rrrrr',['$n_s$ ($10^{14}$ m$^{-2}$)','Optimal sink (K)','$T$ range (K)','Worst WPE (\\%)','Best WPE (\\%)'],[(f"{r['ns']/1e14:.0f}",f"{r['improved_robust_optimum']['optimal_sink_K']:.0f}",f"{r['improved_robust_optimum']['best']['T_K']:.3f}--{r['improved_robust_optimum']['worst']['T_K']:.3f}",f"{100*r['improved_robust_optimum']['worst']['eta']:.6f}",f"{100*r['improved_robust_optimum']['best']['eta']:.6f}") for r in cert])
s+='\\begin{figure}[H]\\centering\\includegraphics[width=\\linewidth]{figures/r6_thermal_metal.pdf}\\caption{Left: fixed-frequency isothermal mid-IR nodes; connecting lines are graphical interpolants. Right: finite-conductivity even TM propagation loss at 4.04682 THz; sidewalls remain PEC. The Drude inputs are illustrative, and no exact combined lossy-port solution is implied.}\\end{figure}\n'
s+=table('Examples of the exact-identity activity bound in the resonant single-pair rate model. The internal fraction and the ceiling exclude optical extraction and auxiliaries.','rrrrr',['$T$ (K)','Structure','$s$ (ps$^{-1}$)','Internal fraction (\\%)','Activity ceiling (\\%)'],[(r['T_K'],r['tag'],r['stim_ps'],f"{100*r['internal_optical_fraction']:.4f}",f"{100*r['activity_WPE_upper']:.4f}") for r in bo['kinetic'] if r['stim_ps']==10])
import re
s=re.sub(r'(?<=\$)(-?[0-9.]+)e([+-]?[0-9]+)(?=\$)',lambda m:m.group(1)+r'\times10^{'+str(int(m.group(2)))+'}',s)
s=s.replace(r'Im $\chi(18$ meV$)$',r'$\operatorname{Im}\chi(18\,\mathrm{meV})$')
(root/'r6_tables.tex').write_text(s)
