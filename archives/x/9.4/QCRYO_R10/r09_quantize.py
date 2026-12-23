#!/usr/bin/env python3
"""Define exact integer candidate data from numerical spectral construction; rounding is not a proof step."""
import numpy as np
from pathlib import Path
P=Path(__file__).resolve().parent
for p,q in [(1,1),(1,-1),(-1,-1)]:
 f=np.load(P/f'r09_candidate_{p}_{q}.npz')
 np.savez_compressed(P/f'r09_rational_{p}_{q}.npz',r=np.rint(f['v'].real*1e15).astype(np.int64),i=np.rint(f['v'].imag*1e15).astype(np.int64),ef=np.rint(f['ef']*1e14).astype(np.int64),bf=np.rint(f['bf']*1e14).astype(np.int64),n=f['n'],m=f['m'],p=p,q=q)
