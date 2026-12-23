"""Regenerate R04 frontier from exact certified breakpoints."""
from fractions import Fraction
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
r=json.loads((root/'results_r04.json').read_text())['exact_qutrit'];x=[float(Fraction(v)) for v in r['breakpoints']]+[.68];y=[float(Fraction(a['objective'])) for a in r['endpoints']]+[1/14]
fig,ax=plt.subplots(figsize=(6.2,3.65));ax.axvspan(0,x[0],alpha=.13,color='gray');ax.plot(x,y,'o-',lw=2,color='#134B70');ax.text(.012,.31,'Infeasible',rotation=90,va='center',color='#555555');ax.set(xlim=(0,.68),ylim=(0,.48),xlabel=r'Variance ceiling $v=\mathrm{Var}(W/E_0)$',ylabel=r'Minimum $\Sigma/\log 2$');ax.grid(alpha=.18);fig.tight_layout();fig.savefig(root/'frontier_r04.pdf');plt.close(fig)
