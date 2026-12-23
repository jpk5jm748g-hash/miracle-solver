# R20 Proof and Reproducibility STATUS

**Reference date:** 2026-11-24 KST. **Author:** Han Jae Jun, Chungnam National University. **Cumulative:** R01–R20.

**Overall original universal optimality target: NOT CLOSED.** All six audit research directions have received substantive proved results. No numerical result is taken as a proof of a universal optimum.

| Scope | Status | Proof/verification boundary |
|---|---|---|
| E01 twisted packet at first wrap | REPAIRED | Exact discrete Fourier proof; no false exponential suppression of opposite winding. |
| E02 generator commutation | REPAIRED | Uniform loss commutes separately with Hamiltonian and dephasing generators on vacuum/one-excitation algebra; Hamiltonian and dephasing need not commute. |
| E03 finite renewal resolvent | REPAIRED | Actual finite momentum grid and E(k+q)-E(k); exact rational test 1/4 versus wrong 1/3. |
| R15 full algebra local Lindblad bound | PROVED | Explicit cb-norm path matrix and exponential envelope; general optimal velocity constant not established. |
| R16 noncommuting exclusion channel | CLOSED in defined model | Exact Poisson first-passage erasure channel, sharp high-fidelity speed nu; actual multicarrier dynamics. |
| R16 interacting dressed mirror | CLOSED in defined class | Exact all-sector reflection; optimal under stated coupling cap and dressed-path full-register mirror requirement. Simultaneous dissipative perturbation has diamond-error bound, not fixed-noise asymptotic saturation. |
| R17 general open power-law bound | PROVED | Summable decay, explicit convolution constant; optimal open-system cone remains unproved. Known Hamiltonian scaling distinguished from new derivations. |
| R17 translation-invariant hopping front | CLOSED in defined class | Finite first moment; directional supremal group velocity, wavepacket saturation. |
| R18 finite and infinite open systems | PROVED | Explicit uniform operator and diamond-error bounds; joint scaling under stated buffer/tail condition; no universal convergence outside it. |
| R19 correlated Gaussian block dephasing | CLOSED in defined class | Single-letter capacity by degradability, computable simplex maximum; exact collective-dephasing capacity; repeated blocks independent. |
| R19 general mixed damping/dephasing | PARTIAL | Exact zero-capacity region; rigorous coherent-information lower and data-processing upper bounds. Exact positive interior capacity not established. |
| R20 microscopic link instrument | CLOSED in defined class | Exact dual-rail success and visibility, Gaussian phase and loss factorization under stated hypotheses. |
| R20 finite scheduling | CLOSED for stated certificates and example | Bellman sufficient condition for all causal policies, exact three-link optimum 43/543 per slot; 19 rational inequalities. General continuous-state/multichain optimum or unrestricted quantum network processing not claimed. |
| Real-device performance | NOT MEASURED | Synthetic link parameters; hardware calibration/latencies/errors must be independently established. |

## Numerical and reproduction ledger
- New executable `source/verify_r15_r20.py`: **550 checks PASS**. Exact rational checks distinguished from double-precision matrix and entropy checks. Largest reported floating residual: 6.206335383118183e-16. See `results/r20_verified_results.json`, `results/r20_run.txt`.
- R01–R14: **16/16 previous verification programs rerun successfully** in isolated copy; `results/r20_reruns/replay_index.json` and each program log.
- R20 exact three-link rate: 43/(543 Delta); at Delta=0.001 s, 79.1896869245 ideal Bell pairs/s. Always keep: 74.2387771907/s; always reset: 41.6666666667/s. All are model evaluations.
- R19 example p=0.8, |c|^2=0.6: numerical evaluations of proved bounds 0.2011085871 and 0.5062152409 qubits/use; not outward-rounded intervals or exact capacity.
- Cumulative PDF: 108 A4 pages; submission main: 97 A4 pages; supplementary proofs: 12 A4 pages; standalone expanded source also compiles to 108 A4 pages. Page-box text bounds, page size and blank-page checks pass for all four build variants; 21 selected cumulative pages rendered for visual review. No overfull or undefined-reference warnings in final cumulative build. Supplementary cross-reference rerun performed separately; build records in `results/r20_build_checks.json`.
- Old R01–R14 content is cumulative, with targeted E01–E03 repairs, updated abstract and scope ledger, and appended new proof modules. Old theorem numbering is retained. The R14 audit report is retained for traceability; its three local errors are superseded by this revision.

## Exact remaining interfaces
1. Sharp operational velocity/optimal constants for arbitrary bounded noncommuting, nonintegrable open interacting lattices, especially fixed positive noise and arbitrary nonseparable seams (R15/R16).
2. Sharp general open-system long-range propagation scale and constants, not merely summable algebraic tails (R17).
3. Joint thermodynamic limits outside the explicit buffer/tail conditions (R18).
4. Exact regularized positive quantum capacity in the mixed amplitude-damping/dephasing interior and arbitrary cross-block memory (R19).
5. Unrestricted many-link quantum processing and continuous-state hardware optimization beyond the specified finite instrument and policy class (R20).

The work uses standard quantum dynamics, quantum information and probability; results do not establish experimental supremacy or a universal solution. Earlier R14 numerical/audit records are preserved separately.
