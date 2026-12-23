# QSI-29 exact local proof ledger

1. Geometry: edge (r,a) connects A_r to B_{r-o_a}; L>=2 makes all four neighboring vertices distinct. Each color appears once at each vertex. Each matching covers all spin edges once. All six partitions of exchange bonds have size Nt. VERIFIED by the combinatorial argument and independent incidence code.
2. Pair state: normalized two-spin vector sqrt(1-p)|up down> + conj(z)/|z| sqrt(p)|down up>, z oriented exchange; transverse marginals zero, z means +/- (1/2-p), variance y^2=p(1-p). Exchange expectation -2|z|y. CLOSED.
3. Tensor state: selected tetrahedra have zero charge, opposite tetrahedra have independent marginals and two positive/two negative means; <Q^2>=4y^2. All unselected exchange expectations zero. E/Nt=Uy^2-2*jbar*y. Min y=min(jbar/U,1/2), select jbar>=j1. CLOSED.
4. Parity: the QSI-21 four-star bound holds for all states using two parity-sector Cauchy-Schwarz; two outer tetrahedra per exchange. |V| expectation/Nt<=8 j2 sqrt(r)<=8 j2 sqrt(d). Complete square to get lower energy -32j2^2/U. Rayleigh--Ritz upper bound and this lower bound yield the quadratic-root enclosure for d0, and r0>=u^2/(64 j2^2). CLOSED.
5. Ground Lehmann: m0=1/4, m1=-<V>/Ns>=u/2, m2<=12J^2. Ground support E>=0. Cauchy-Schwarz gives positive inelastic weight. First moment below u<=u/4; above R=96J^2/u<=u/8; inside [u,R]>=u/8, so mass>=u/(8R). CLOSED.
6. Fourier: unitary mode Parseval transfers the site average, not pointwise response or a transverse lower bound. CLOSED.
7. Gaussian: j1 Lipschitz sigma/sqrt(Nb), folded-normal expectation; j2 same Lipschitz and Jensen upper bound. Union bound at delta. CLOSED finite-volume confidence.
8. Spectral handoff: a lower bound on momentum-resolved inelastic static weight and identification of the transverse gauge mode are not supplied by averaged finite-energy spectral mass. NOT CLOSED. No inference to a gapless photon or deconfinement.

See Main Theorems 17.1 and 17.2, Supplement S22, and numerical certificates. The finite tests are implementation audits, not a substitute for the proofs.
