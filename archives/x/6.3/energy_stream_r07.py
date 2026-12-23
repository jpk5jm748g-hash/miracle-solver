#!/usr/bin/env python3
"""Memory-reduced 32-degree energy proposal using unchanged continuum certification.
The original proposal allocates a full A*A temporary for np.linalg.norm; a
column contraction removes that temporary. No accepted interval uses floating
quadrature or this proposal's objective.
"""
import inspect
import helium_r04 as r
src=inspect.getsource(r.propose)
assert 'norms=np.linalg.norm(A,axis=0)' in src
src=src.replace('norms=np.linalg.norm(A,axis=0)','norms=r_sqrt(np.einsum("ij,ij->j",A,A,optimize=False))')
# The exact same proposal basis, quadrature and Gram matrices are used.
import numpy as np
r.__dict__['r_sqrt']=np.sqrt
exec(src,r.__dict__)
if __name__=='__main__':
 from fractions import Fraction as F
 r.testmul();r.check_hnum();r.run(32,1,F(1),F('7294.29954171'))
