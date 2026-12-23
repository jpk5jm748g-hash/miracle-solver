# UQS R02 cumulative audit — 2026-11-30 KST

Overall: **PARTIAL / NOT GLOBALLY CLOSED**. R01 proof corpus retained; R02 adds explicit theorems and independently reproducible code. No unsupported claim of global exactness, experimental device performance or peer review.

| Obligation | New status and precise scope |
|---|---|
| 1 Hamiltonian correspondence | CLOSED for finite-dimensional encoded isometries; bounded mismatch and graph-norm certificates for specified classes. |
| 2 Digital/analog distinction | CLOSED as mathematical comparison; physical analog couplings still require calibration. |
| 3 Product formula and qubitization | CLOSED for stated bounded generators and exact abstract oracle access. Generalized QSP polynomial completion/peeling and exact rational acceptance proved. Six local circuit certificates. A provably terminating exhaustive fallback is described mathematically but not implemented; efficient classical high-degree phase synthesis and native gate precision not established. |
| 4 Continuum/truncation | CLOSED for graph-domain bounded sublinear relative perturbations, including the stated finite-particle periodic inverse-distance model and finite U(1) lattice flux models; general renormalized continuum QFT, effective coefficient quadrature, arbitrary singularities OPEN. |
| 5 Resources | CLOSED for stated finite-alphabet counting, connectivity, and exact three-family all-integer optimum; unrestricted approximate/physical resource optimum OPEN. |
| 6 Noise | End-to-end Choi channel and calibrated finite-shot certification proved; arbitrary drift, SPAM, leakage, inter-run memory and actual device measurements absent. |
| 7 Many-body verification | R01 witness/counterexample retained; unrestricted scalable universal certification OPEN. |
| 8 Ultimate architecture | Deterministic abstract compiler and 196-gate certified ring instance. No global optimum over all possible devices/cost models. |
| Physical-law reconstruction | Short-time channel inversion stable modulo scalar energy with explicit no-alias bounds; unrestricted finite-time identification nonunique. |

## Execution provenance
- Local Python 3.13.5 / NumPy 2.3.5 / SciPy 1.17.0 / SymPy 1.14.0: R02 GQSP polynomial verification and merged optimizer PASS. Polynomial normalization and residual are Gaussian-rational; matrix comparisons are ordinary floating-point. Degree 14 at tau=1/2: certified vector bound below 0.001, 14 controlled forward walk calls and 7 unconditional inverse calls.
- Exact all-integer certified family minimum: 196 primitive gates, 12 steps, error bound 7147/750000 under hypothetical per-gate half-diamond error 1e-6 and zero other errors. R01 gate count 364; not a hardware measurement. R01 source results retained in historical files.
- GitHub: public standard-only symbolic test success. Commit 31e790bfab363af6824c8157730477b19ee92d46, run 46362596121, job 141660899713. Python 3.12.16 / SymPy 1.13.3. See GITHUB_STATUS.json and workflow source. No unpublished project coefficients or manuscript uploaded. Draft PR #43 open and unmerged. No private or paid runner requested; full manuscript not externally checked.
- Deepnote R01 historical status: quota blocked, no external run. See DEEPNOTE_STATUS.json.
- No experimental measurements or formal proof-assistant kernel verification. No claim that floating-point matrix results are rigorous intervals.

## Manuscript verification
25-page A4 cumulative PDF compiled; no overfull boxes or undefined references in final TeX log. All pages rendered for visual inspection. SHA-256 manifest covers delivered files excluding the manifest itself. No old PDF/source duplicated in slim archive.
