#!/usr/bin/env python3
"""Independent finite-matrix verification of the exact local QSI-19 norm.

This code is a check of the mathematical derivation, not an origin of the proof.
It uses an actual 16-spin computational basis (4 central + 12 peripheral)
and does not truncate the star Hilbert space.
"""
from itertools import combinations
from math import sqrt
import json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import svds

center = list(combinations(range(4), 2))
dest = [tuple([i]) for i in range(4)] + list(combinations(range(4), 3))
A = np.zeros((8, 6), np.int64)
for j, pair in enumerate(center):
    for i in range(4):
        target = tuple(sorted(set(pair).symmetric_difference({i})))
        A[dest.index(target), j] = 1
G = A.T @ A
expected = np.array([0, 0, 4, 4, 4, 12], dtype=float)
eig = np.linalg.eigvalsh(G)
assert np.allclose(eig, expected, atol=1e-13)
assert np.all(G.sum(axis=1) == 12)

ns = 1 << 16
bits = np.fromiter(((s & 15).bit_count() for s in range(ns)), dtype=np.int8, count=ns)
sources = np.flatnonzero(bits == 2)
src_index = {int(s): j for j, s in enumerate(sources)}
row, col = [], []
for state in sources:
    for ci in range(4):
        for leaf in range(4 + 3*ci, 7 + 3*ci):
            if ((state >> ci) & 1) != ((state >> leaf) & 1):
                row.append(int(state ^ (1<<ci) ^ (1<<leaf)))
                col.append(src_index[int(state)])
Bdp = coo_matrix((np.ones(len(row)), (row,col)), shape=(ns,len(sources))).tocsr()
s_max = float(svds(Bdp, k=1, return_singular_vectors=False, tol=1e-11, maxiter=3000)[0])
assert abs(s_max - 4*sqrt(3)) < 1e-8

# Exact saturating state from the four spin-3/2, total magnetization-zero stars.
# For each centre bit 1, the symmetric 3-leaf magnetization -1/2 has 1 leaf-up;
# for centre bit 0, the symmetric 3-leaf magnetization +1/2 has 2 leaf-up.
psi = np.zeros(len(sources), dtype=float)
for ci_set in center:
    centers = sum(1<<i for i in ci_set)
    groups = []
    for i in range(4):
        count = 1 if i in ci_set else 2
        groups.append([sum(1<<(4+3*i+j) for j in subset)
                       for subset in combinations(range(3), count)])
    for b0 in groups[0]:
        for b1 in groups[1]:
            for b2 in groups[2]:
                for b3 in groups[3]:
                    state = centers|b0|b1|b2|b3
                    psi[src_index[state]] += 1.0
psi /= np.linalg.norm(psi)
coeff = np.linalg.norm(Bdp@psi)**2
assert abs(coeff-48) < 1e-12
print('Gram eigenvalues =', eig)
print('16-spin boundary C shape', Bdp.shape, 'nonzeros', Bdp.nnz)
print('largest singular norm =',s_max)
print('exact saturating coefficient =',coeff)

summary={
 'claim':'QSI-19 exact finite-neighborhood comparison',
 'six_by_six_gram_eigenvalues':[0,0,4,4,4,12],
 'full_basis_dimensions':65536,
 'local_ice_basis_dimension':24576,
 'sparse_offdiagonal_nonzeros':int(Bdp.nnz),
 'computed_norm':s_max,
 'proved_norm':'4*sqrt(3)*Jmax',
 'short_time_optimal_coefficient':coeff,
 'proven_bound':'sin(min(4*sqrt(3)*Jmax*abs(t)/hbar, pi/2))^2',
 'scope':'local ice; finite full XXZ Hamiltonian; distinct 12 exterior bonds; independent of lattice volume',
 'thermodynamic_deconfinement':'NOT CLOSED',
 'status':'PASS'
}
Path('data/local_R19_certificate.json').write_text(json.dumps(summary,indent=2)+'\n')
