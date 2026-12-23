import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
q=json.loads((ROOT/'r5_quadrupoles.json').read_text());d=json.loads((ROOT/'r5_decision.json').read_text())
qrows=[]
for i,(g,l) in enumerate([(g,l) for g in (0,.2,1) for l in (0,1)]):
    qrows.append(f'{g:g}&{l:g}&{100*q["contrast_without_Q"][i]:+.6f}&{100*q["contrast_with_Q"][i]:+.6f}'+r'\\')
(ROOT/'r5_quad_table.tex').write_text(r'''\begin{table}[ht]\centering\small
\caption{Full eight-nucleus quadrupole stress test. Signed transverse-minus-parallel contrasts in percentage points; neither column is a native measurement.}\label{tab:r5quad}
\begin{tabular}{rrrr}\toprule
$\gamma$ ($\mu$s$^{-1}$)&$\lambda$ ($\mu$s$^{-1}$)&No quadrupoles&With quadrupoles\\\midrule
'''+ '\n'.join(qrows)+r'''\bottomrule\end{tabular}\end{table}
''')
rows=[]
for x in d['decisions']:
    if x['source']=='r5_quadrupoles.csv' and x['gamma']==0: label='R5 eight-nucleus '+('static' if x['switch_rate']==0 else 'switch')
    elif x['source'].startswith('hybrid'): label='14-nucleus scale illustration'
    else:continue
    def sci(v):
        a,e=f'{v:.3e}'.split('e');return f'${a}\\times10^{{{int(e)}}}$'
    rows.append(f'{label}&{x["gain"]:g}&{sci(x["affinity_necessary_real"])}&{sci(x["n_estimate"])}&{sci(x["affinity_sufficient_real"])}'+r'\\')
(ROOT/'r5_decision_table.tex').write_text(r'''\begin{table}[ht]\centering\footnotesize
\caption{Equal-prior 5\% error target for two calibrated directions; numerical count estimates and rounded evaluations of the analytic affinity bounds. The 14-nucleus scale uses the reported theoretical contrast $8.5\times10^{-5}$ from Ref.~\cite{hybrid}, with an assumed midpoint $1/2$, not a reproduced simulation.}\label{tab:r5decision}
\begin{tabular}{lrrrr}\toprule
Model & Gain & Necessary & Estimate & Sufficient\\\midrule
'''+ '\n'.join(rows)+r'''\bottomrule\end{tabular}\end{table}
''')
fig,ax=plt.subplots(figsize=(7,3.5));xx=np.arange(6);ax.axhline(0,color='0.6',lw=.8);ax.bar(xx-.18,100*np.array(q['contrast_without_Q']),.36,label='R4: Q = 0');ax.bar(xx+.18,100*np.array(q['contrast_with_Q']),.36,label='R5: specified Q');ax.set_xticks(xx,['0 / 0','0 / 1','0.2 / 0','0.2 / 1','1 / 0','1 / 1']);ax.set_xlabel('Relaxation / switch rate (per microsecond)');ax.set_ylabel('Signed contrast (percentage points)');ax.legend();fig.tight_layout();fig.savefig(ROOT/'r5_quadrupoles.pdf');plt.close(fig)
