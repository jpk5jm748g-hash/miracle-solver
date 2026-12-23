"""Optional independent QuTiP 5 check for selected R02 pulses. Not executed here."""
from pathlib import Path
import json, math
import numpy as np
import qutip as qt
root=Path(__file__).resolve().parents[1]
for name,v in json.loads((root/'data/r02_summary.json').read_text()).items():
    H=np.array(v['model_H_hundredths'])/100; G=np.array(v['model_G_hundredths'])/100
    d=len(H)//2; H=qt.Qobj(H,dims=[[d,2],[d,2]]); G=qt.Qobj(G,dims=[[d,2],[d,2]])
    b=v['best']; w=b['width']; x=b['center_fraction']; T=2
    U=(-1j*(1-x)*(T-w)*H).expm()*(-1j*(w*H+math.pi*G)).expm()*(-1j*x*(T-w)*H).expm()
    # Logical target X, using Kraus trace contraction; leakage excluded from target not from state.
    A=U.full(); f=np.array([np.sum(abs(A[2:4,e]+A[0:2,2+e])**2)/4 for e in (0,1)])
    grid=np.load(root/'data'/f'r02_grid_{name}.npz')['F'][b['width_index'],b['x_index']]
    assert np.max(abs(f-grid))<=v['fidelity_error']+1e-12
    assert abs(.65*f[0]+.35*f[1]-v['true_F'])<1e-10
    print(name,'QuTiP cross-check passed',f)
