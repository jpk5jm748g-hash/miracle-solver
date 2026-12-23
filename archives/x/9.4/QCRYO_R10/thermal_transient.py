#!/usr/bin/env python3
"""Illustrative mixing chamber dynamics, not a measured fridge transient."""
from pathlib import Path
import numpy as np,json
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent; r=json.loads((p/'results.json').read_text()); A=14e-6/(.02**2-.01**2); c=.05; tau=c/(2*A)
t=np.linspace(0,5*tau,500); rows={}
for label,x in [('Room drive',r['best_room']),('4.2 K CMOS',r['best_cryo'])]:
    q=x['Q'][-1]; Tinf2=.01**2+q/A; T=np.sqrt(Tinf2+(.01**2-Tinf2)*np.exp(-t/tau)); rows[label]={'equilibrium_mK':float(np.sqrt(Tinf2)*1000),'tau_s':tau,'load_W':q}; plt.plot(t,1e3*T,label=label)
plt.axhline(20,ls='--',c='gray',label='Design ceiling');plt.xlabel('Time after load step (s)');plt.ylabel('Mixing chamber (mK)');plt.legend();plt.grid(alpha=.2);plt.tight_layout();plt.savefig(p/'figures'/'transient.pdf',bbox_inches='tight');plt.close();(p/'thermal_transient.json').write_text(json.dumps(rows,indent=2))
