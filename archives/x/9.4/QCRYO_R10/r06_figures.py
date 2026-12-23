import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
x=json.load(open(P/'r06_dressed.json'))['rows'];b=json.load(open(P/'r06_budget.json'))['rows']
fig,ax=plt.subplots(figsize=(6.5,3.5));ax.plot([r['fr_GHz'] for r in x],[-r['chi_half_difference_0_MHz'] for r in x],'-o',label='zero bare photons');ax.plot([r['fr_GHz'] for r in x],[-r['chi_half_difference_8_MHz'] for r in x],'-s',label='eight bare photons');ax.axhline(1.488095238,color='gray',ls='--',label='inherited fixed shift');ax.set(xlabel='Bare resonator frequency (GHz)',ylabel='Half-difference magnitude (MHz)');ax.grid(alpha=.2);ax.legend();fig.tight_layout();fig.savefig(P/'figures/r06_dressed.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.5,3.5));ax.semilogy([r['eta'] for r in b],[r['assignment_upper'] for r in b],'-o',label='Gaussian assignment only');ax.semilogy([r['eta'] for r in b],[r['old_word_bound'] for r in b],'-s',label='R05 transition hazard included');ax.semilogy([r['eta'] for r in b],[r['combined_gate_readout_budget_T1_10ms_Tphi_20ms'] for r in b],'-^',label='new model protocol ceiling');ax.axhline(.01,ls='--',color='gray',label='1% target');ax.set(xlabel='Effective detection efficiency',ylabel='Error upper bound');ax.grid(alpha=.2);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(P/'figures/r06_budget.pdf')
