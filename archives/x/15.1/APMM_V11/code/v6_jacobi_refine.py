#!/usr/bin/env python3
"""V6 repeat on the inherited 5445-dimensional finite surface; no continuum certification."""
from v5_jacobi import run,D,json
x=run(15,33,11,48,.05,6400)
(D/'v6_jacobi_refine.json').write_text(json.dumps(x,indent=2))
