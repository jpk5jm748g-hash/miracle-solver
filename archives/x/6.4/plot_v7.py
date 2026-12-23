"""Reproduce the V7 finite-cutoff trajectory figure from stored results."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
r=json.loads((p/'results_v7.json').read_text())
plt.figure(figsize=(6.4,3.8))
for x in r['cutoff_trajectories']:
    plt.plot(x['time'],x['E'],label=f"K={x['K']}",lw=1.55)
plt.xlabel('Time (dimensionless)')
plt.ylabel('Electric field (dimensionless)')
plt.legend(ncol=2,fontsize=8,frameon=False)
plt.grid(alpha=.18)
plt.tight_layout()
plt.savefig(p/'v7_cutoff.pdf')
plt.close()
