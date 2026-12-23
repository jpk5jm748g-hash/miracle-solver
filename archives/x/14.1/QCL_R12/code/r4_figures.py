"""Render R4 reproducible plots and result tables from completed JSON calculations."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'figures'
def load(s):return json.loads((D/(s+'.json')).read_text())

def table(caption,columns,head,rows):
    return '\\begin{table}[H]\\centering\\small\\caption{'+caption+'}\n\\begin{tabular}{'+columns+'}\\toprule\n'+head+'\\\\\\midrule\n'+'\n'.join(' & '.join(map(str,r))+'\\\\' for r in rows)+'\n\\bottomrule\\end{tabular}\\end{table}\n'
if __name__=='__main__':
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140})
    modes=load('r4_modes');pauli=load('r4_pauli');feed=load('r4_feedback');bias=load('r4_bias');cert=load('r4_continuous');best=cert['best'];rel=load('r4_reliability')
    r=modes[0]['root'];x=r['mode_frequencies_THz'];fig,ax=plt.subplots(figsize=(6.8,3.3));ax.plot(x,r['dark_gain_cm'],'o-',ms=3,label='Dark gain');ax.plot(x,r['gain_cm'],'s-',ms=3,label='Saturated gain');ax.plot(x,r['loss_cm'],'--',label='Total loss');ax.set(xlabel='TE10 longitudinal frequency (THz)',ylabel='Gain or loss (cm$^{-1}$)');ax.legend(frameon=False);fig.tight_layout();fig.savefig(F/'r4_modes.pdf');plt.close(fig)
    r=pauli[2];fig,ax=plt.subplots(figsize=(6.8,3.4));g=np.array(r['energy_grid_eV']);dE=r['dE_eV'];
    for i,p in enumerate(r['energy_distributions']):ax.semilogy(g,np.maximum(np.array(p)/dE,1e-14),label='Subband '+str(i+1))
    ax.set(xlabel='Total electronic energy (eV)',ylabel='Probability density (eV$^{-1}$)',ylim=(1e-7,1e2));ax.legend(frameon=False,ncol=2);fig.tight_layout();fig.savefig(F/'r4_pauli.pdf');plt.close(fig)
    r=load('r4_thermal_design');fig,ax=plt.subplots(figsize=(6.8,3.4));ax.scatter([v['T_high'] for v in r['rows']],[100*v['eta_worst'] for v in r['rows']],s=7,alpha=.35,label='Integer-loss feasible cases');ax.scatter([best['T_high']],[100*best['eta_worst']],s=75,marker='*',label='Continuous-loss optimum candidate');ax.set(xlabel='Worst core temperature (K)',ylabel='Worst-case chip WPE (%)');ax.legend(frameon=False);fig.tight_layout();fig.savefig(F/'r4_robust.pdf');plt.close(fig)
    tx=table('Exact-fraction restricted optimization, rounded outward bounds for the continuous mirror-loss optimum. The robust temperature and power ranges are for the incumbent.','@{}lr@{}','Quantity & Value',[
        ('Stage count / width / length',f"{best['N']} / {best['width_um']:.0f} $\\mu$m / {best['length_mm']:.2f} mm"),('Active thickness',f"{best['thickness_um']:.4f} $\\mu$m"),('Outcoupling loss',f"{best['alpha_out_cm']:.1f} cm$^{{-1}}$"),('Equal mirror reflectivity',f"{best['reflectivity']:.6f}"),('Peak temperature interval',f"{best['T_low']:.4f}--{best['T_high']:.4f} K"),('Chip WPE lower/upper optimum bounds','3.44238199--3.44325279\\%'),('Incumbent WPE range',f"{100*best['eta_worst']:.6f}--{100*best['eta_best']:.6f}\\%"),('Optical output range',f"{best['P_low_W']:.6f}--{best['P_high_W']:.6f} W"),('Minimum slope margin',f"{best['stability_margin']:.6f}")])
    (ROOT/'r4_tables.tex').write_text(tx)
    tx=table('Eight independent coarse-grid bias points of the nominal mid-IR stack at 300 K. The selected-pair inversion and full target-band margin can differ; no sampled point exceeds the modeled loss.','@{}rrrr@{}','Field (kV/cm) & Pair inversion & Pair gain (cm$^{-1}$) & Peak margin (cm$^{-1}$)',[(f"{v['field_eV_nm']*1e4:.0f}",f"{v['chosen']['inversion']:.6f}",f"{v['chosen']['gain_cm']:.4f}",f"{v['peak_margin_cm']:.4f}") for v in bias])
    tx+=table('Stimulated single-pair Poisson feedback. These are pair-clamped candidates, not full-spectrum solutions. The separate 0.025 nm calculations quantify mesh sensitivity.','@{}rrrrr@{}','Mesh (nm) & $k$ (W/m K) & $T$ (K) & $P$ (W) & WPE (\\%)',[(f"{v['root']['dx_nm']:.4f}",f"{v['k']:.0f}",f"{v['root']['T']:.5f}",f"{v['root']['Pout_W']:.6f}",f"{100*v['root']['WPE']:.6f}") for v in feed])
    tx+=table('Phase-resolved all-transition stationary TE$_{10}$ branches at both thermal endpoints. Temperature-root and stationary population residuals are separate quantities.','@{}lrr@{}','Quantity & Favorable & Adverse',[(name,fmt(modes[0]),fmt(modes[1])) for name,fmt in [('$k$ (W/m K)',lambda v:f"{v['k']:.0f}"),('$T$ (K)',lambda v:f"{v['root']['T']:.6f}"),('Output (W)',lambda v:f"{v['root']['Pout_W']:.6f}"),('Input (W)',lambda v:f"{v['root']['Pin_W']:.6f}"),('Chip WPE (\\%)',lambda v:f"{100*v['root']['WPE']:.6f}"),('Active modes',lambda v:str(v['root']['active_modes'])),('Largest inactive margin (cm$^{-1}$)',lambda v:f"{v['root']['max_inactive_margin_cm']:.6f}"),('Peak heat residual (K)',lambda v:f"{v['heat_defect_K']:.2e}"),('Poisson defect (V)',lambda v:f"{v['root']['poisson_defect_V']:.2e}"),('Scalar local residual slope',lambda v:f"{v['local_residual_slope']:.6f}")]])
    tx+=table('Self-consistent scalar-energy Pauli transport. Bias rounding is disclosed independently from stationary residuals. Tail probability is for the top 30 meV of the computational window.','@{}rrrrrr@{}',r'T (K) & $\Delta E$ (meV) & States & Inversion & $J$ (kA/cm$^2$) & $\langle K\rangle$ (meV)',[(f"{v['T']:.0f}",f"{v['dE_eV']*1000:.1f}",str(v['nstates']),f"{v['chosen_inversion']:.6f}",f"{v['J_kAcm2']:.6f}",f"{v['mean_kinetic_eV']*1000:.5f}") for v in pauli])
    (ROOT/'r4_appendtables.tex').write_text(tx)
