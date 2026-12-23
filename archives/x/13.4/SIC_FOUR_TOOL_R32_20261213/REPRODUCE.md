# R17 exact replication guide

Requirements: Python 3 with `sympy` and `numpy` for inherited R1–R16 tests, Bash, and pdflatex with the packages referenced in the source files. R17's new verifier uses the Python standard library plus the inherited local R16 module. Numerical discovery or SciPy is **not** needed for exact validation.

Run from the release root:

```bash
bash code/run_verification_r17_incremental.sh
# Optional exhaustive recursive replay, potentially substantially slower:
bash code/run_verification_r17.sh
sha256sum -c SHA256SUMS.txt
```

The full recursive chain includes exact low-dimensional Gram and projector tests, the finite abelian classification, 4,096 dimension-five sign phase assignments, previous near-SIC rational interval checks, the full 144-entry independent R17 matrix-vs-cocycle Hessian check, exact Q(sqrt(5)) LDL^T reconstruction and the fixed twelve-phase 160-digit rational square-root intervals. This release records the component-by-component results in `logs/R17_COMPONENT_VERIFICATION.txt` and the successful accelerated independent R9–R17 chain in `logs/R17_INCREMENTAL_CHAIN.txt`. The original fully recursive attempt was stopped by its runtime limit after R1–R8 and accelerated R9 passed; its partial output is retained under `logs/R17_RECURSIVE_ATTEMPT_PARTIAL.txt`.

Recompile the paper (requires LaTeX toolchain):

```bash
pdflatex -interaction=nonstopmode -halt-on-error Main.tex
pdflatex -interaction=nonstopmode -halt-on-error Main.tex
pdflatex -interaction=nonstopmode -halt-on-error Supplementary.tex
pdflatex -interaction=nonstopmode -halt-on-error Supplementary.tex
```

The Supplementary printed page counter continues from Main. Merge the PDFs in Main-then-Supplementary order to regenerate Cumulative_Master.pdf. Regenerate SHA256SUMS.txt after intentional changes; it hashes all deliverables other than itself.

The R17 deficit formula is `Delta_5=12/25 - T/(750*sqrt(6)) = (12/25)*(1-T/(360*sqrt(6)))`. Using the normalized relative moment gap without the factor 12/25 changes the reported decimal; it does not change the verified bound of 10^-40.

Status: exact rank-one SIC existence in every dimension **NOT CLOSED**.

## R18 replication (2026-11-24)

From the release root, run `bash code/run_verification_r18.sh` to reproduce the two new exact certificates. SymPy is required. To additionally replay all previous tests, run the inherited R17 script separately; prior logs are preserved, not claimed as newly rerun in R18. Main is 49 pages; Supplementary starts at printed page 50. Recompile Main and Supplementary twice each, then merge with `pdfunite Main.pdf Supplementary.pdf Cumulative_Master.pdf`. The final proof status remains NOT CLOSED for universal existence.

## R19 replication (2026-11-24)

Requirements: Python 3, SymPy and NumPy; mpmath is optional for rerunning numerical discovery. Execute `bash code/run_verification_r19.sh` from the release root. This imports and replays the R18 d=6 algebraic verifier, exhaustively checks all 24 finite-field rank certificates, verifies the immutable six high-precision rational candidates by integer arithmetic, and compares the exact structural regressions d=2,...,32. `logs/R19_EXACT_REPLAY.txt` records the successful executed replay. It does not replay the entire inherited R1–R18 chain.

Optional numerical discovery (will overwrite the candidate JSON; preserve the immutable release first): `OPENBLAS_NUM_THREADS=1 python code/verify_r19_projections.py` then `OPENBLAS_NUM_THREADS=1 python code/refine_r19_candidates.py`. These steps use floating-point numerical searches, not proof. Run the immutable exact checker separately for the stored fixed witnesses. Main is 54 pages; Supplementary starts at page 55. Compile each LaTeX source twice, then `pdfunite Main.pdf Supplementary.pdf Cumulative_Master.pdf`.

## R20 replication (2026-11-24)

Run `bash code/run_verification_r20.sh` from the release root (Python 3, SymPy, NumPy). This executes the exact Grassl dimension-twelve quotient-ring and finite-field rank verification, exact qutrit recurrence checks, and separate numerical projection regressions. It writes `certificates/r20_d12_exact.json` and `certificates/r20_descent.json`; the executed output is retained in `logs/R20_EXACT_AND_NUMERIC_REPLAY.txt`. No historical full-chain rerun is claimed. The algebraic critical-value theorem specifies an exact decision procedure but does not claim to have computed every stationary gap. Main is 58 pages; Supplementary begins at printed page 59. Compile each source twice and merge using `pdfunite Main.pdf Supplementary.pdf Cumulative_Master.pdf`. All historical exact certificates remain in the archive. The universal SIC existence condition remains NOT CLOSED.

## R21 replication (2026-11-25)

Run `bash code/run_verification_r21.sh` for exact integer quotient-ring and finite-field d=7 proofs plus exact cyclotomic Gram regressions. The result is in `certificates/r21_exact.json`. Historical drivers were replayed in a separate copy to preserve original certificates: `run_verification_r8.sh`, `run_verification_r17_incremental.sh`, `run_verification_r18.sh`, `run_verification_r19.sh`, `run_verification_r20.sh`. All five exited zero. See `logs/R21_HISTORICAL_REPLAY.txt`. The accelerated R9 grid recheck substitutes for the slower original R9 recursive driver. This does not claim that all earlier source lines or every optional diagnostic were independently formally verified. The R21 driver output is in `logs/R21_EXACT_REPLAY.txt`.

For the current release compile Main.tex and Supplementary.tex twice with pdflatex. Main is 62 pages; Supplementary begins at printed page 63 and is 31 pages. `pdfunite Main.pdf Supplementary.pdf Cumulative_Master.pdf`. The R21 explicit stationary gap is a sufficient convergence threshold, not a universal witness. Verify the final archive using `sha256sum -c SHA256SUMS.txt` before running code that may regenerate certificates.

## R22 replication (2026-11-26)

Run `bash code/run_verification_r22.sh` from the release root. Python 3 and SymPy are required. The new verifiers reproduce the cyclic WH d=8 quotient-ring identities and phase-zero modular ranks, conjugate ghost example, and exact CRT rational bounds for dimensions 2 through 256. See `logs/R22_EXACT_REPLAY.txt`. Compile Main.tex and Supplementary.tex twice with pdflatex, then `pdfunite Main.pdf Supplementary.pdf Cumulative_Master.pdf`. Main is 66 pages; Supplementary starts at page 67 and is 31 pages. Verify hashes before regenerating certificates. Prior verification logs were retained; no fresh full historical replay claimed.

## R23 replication (2026-11-27)

Run `bash code/run_verification_r23.sh` (Python standard library only). Reproduces exact cyclotomic count-vector checks, rational small-prime Hessian classifications, exact normalized gradient step and canonical skew-part identities. Output `certificates/r23_exact.json` and executed `logs/R23_EXACT_REPLAY.txt`. Main R23 proves the all-dimensional statements; the new finite regressions do not prove new exact SIC dimensions. Compile Main.tex and Supplementary.tex twice each with pdflatex, then `pdfunite Main.pdf Supplementary.pdf Cumulative_Master.pdf`. Main 70 pages, Supplementary 31 pages (starts at printed page 71). R22 input archive hashes verified 119/119 before editing. Verify new hashes before rerunning any certificate-generating script.

## R24 replication (2026-11-28)

Run `bash code/run_verification_r24.sh` from the release root (Python 3, SymPy). It generates `certificates/r24_exact.json`; executed output is in `logs/R24_EXACT_REPLAY.txt`. The input R23 digest list was checked in full. The R22 exact dimension-eight and R23 exact scripts were rerun in a separate copy so historical certificates remain byte-identical; see `logs/R24_SELECTED_HISTORICAL_REPLAY.txt`. No external solver was needed. Recompile Main.tex and Supplementary.tex twice, then `pdfunite Main.pdf Supplementary.pdf Cumulative_Master.pdf`. Main 75 pages, Supplementary 32 pages starting at printed page 76. Universal SIC existence remains NOT CLOSED. Verify digests before any certificate-regenerating command.

## R25 replay

From the package root, run `bash code/run_verification_r25.sh` with Python 3 and SymPy. The script uses exact rational congruence elimination and monic polynomial quotients. It records six trace-signature examples, the 63 d=8 discriminants (10 distinct forms), four rational orientation examples, 8 d=6 marginal and 27 Pauli identities, and three full Fourier-Pauli residual decompositions (83 Weyl labels). It writes `certificates/r25_exact.json`. The executed output is `logs/R25_EXACT_REPLAY.txt`; the input digest check is `logs/R25_R24_INPUT_HASH_REPLAY.txt`. The d=6 script reads the inherited coordinate construction only, without overwriting historical certificates. Recompile Main.tex and Supplementary.tex with pdfLaTeX twice; Supplementary starts at page 80; merge with `pdfunite Main.pdf Supplementary.pdf Cumulative_Master.pdf`. No external solver was used. No claim of full historical replay or arbitrary-dimensional existence is made.

## R26 exact enumeration and external evidence

`bash code/run_verification_r26.sh` runs exact local Python/SymPy quotient arithmetic, verifies the two small-dimensional certificates, a bounded rational qutrit search, and three rejection tests. See `certificates/r26_exact.json`. For a finite demonstration: `python code/verify_r26.py --dimension 3 --max-height 1`. Removing the height cap requests the unbounded exact enumeration. All-dimensional termination is a theorem-dependent mathematical result, not a practical execution-time bound.

The external proof was not re-run in this release. Its pinned repository, job and source paths are in `logs/R26_EXTERNAL_FORMAL_EVIDENCE.txt`. To independently replay the external source, in a separate working directory on an appropriately provisioned GitHub-hosted runner with the pinned toolchain: clone `https://github.com/marozols/SIC-existence`, check out `91e3a438beb8dd4f580fd56195479981f0db49bd`, install the `lean-toolchain` version via elan, run `lake exe cache get` and `lake build`. Inspect the exported theorem's axiom report and the exact build commit. This is a reproduction recipe, not a claim that the author initiated a new GitHub run. No project-specific private source needs to be shared with public GitHub.

## R27 replication — 2026-12-01 KST

Run `bash code/run_verification_r27.sh` in the package root with Python 3 and SymPy. It writes `certificates/r27_exact.json`. The executed output is in `logs/R27_EXACT_REPLAY.txt`. Exact integer exponents check the full transported cyclic symmetry, modular conjugator and Fourier/chirp covariance. The d=2,3 fixed rays are certified by rational quotient-ring arithmetic. Finite tests do not establish the external arithmetic theorem or evaluate new high-dimensional exact coordinates. The R26 exact certificate was replayed in a separate copy and matched its archived bytes. The source audit is in `logs/R27_EXTERNAL_SOURCE_AUDIT.txt`.

The analytical deterministic projected-grid method in Main R27 is a specified finite exhaustive algorithm with exact real-algebraic sign comparisons, not an executed search at the universal threshold. Its termination uses the imported existence theorem. The stochastic theorem concerns ideal isotropic Gaussian restarts with exact threshold membership, not finite-precision simulations. The unmodified gradient method has a proved computational-basis counterexample. No new external solver run occurred. Recompile Main.tex with pdfLaTeX until references stabilize, then Supplementary.tex twice (starting at printed page 90), then `pdfunite Main.pdf Supplementary.pdf Cumulative_Master.pdf`. Main 89 pages, Supplementary 33 pages, total 122 A4 portrait pages. Verify SHA256SUMS.txt before regenerating any certificates.

## R28 replication — 2026-12-02 KST

Run `bash code/run_verification_r28.sh`. The local exact implementation uses Python and SymPy for prime and real-field tests, integer NTTs and centered CRT, and a direct integer cross-check. The `data/r28_d64_c0.csv` file is the unchanged public decimal vector with verified Git blob identifier. `certificates/r28_exact.json` gives the bound, prime product, exact numerator and denominator. All strict claims are exact. Direct replay intentionally adds cubic work; the theoretical transform complexity is not an executed speed comparison. No new external solver execution. Check `SHA256SUMS.txt` before regenerating artifacts.

## R29 exact discovery and measurement architecture

`bash code/run_verification_r29.sh` reproduces the exact perturbation, fixed-label, Bell circuit, and dimension-nine Fourier certificates. `python code/r29_bounded_discovery.py 2` executes the full bounded search in the qubit case, with exact algebraic root isolation and evaluation. The `--cap` argument guards the quotient size; a cap is a resource stop, not nonexistence. The general method has enormous worst-case cost. `python code/verify_r29_d9_direct_optional.py` is the slower independent direct check; the R29 execution of this optional code was stopped after four rows and is not certified as a complete replay. Its output (if completed) is a distinct JSON file. The complete reduced proof is `verify_r29_d9.py`. Use Python 3 and SymPy. No external specialized solver required for the executed tests.

## R30
From the package root run `bash code/run_verification_r30.sh`. This executes exact rational-function trace forms and cyclotomic/integer sector checks, recreating `certificates/r30_exact.json` and `certificates/r30_sectors.json`. Expected: six trace-count cases, 24 trace forms, three sign/inertia regressions and four qubit quartics; 18,495 square-dimensional phase comparisons; d9 spectral projection rank 4. The reduced qubit quotient dimension is 4, not the full 81. No claim of executing the generic prefix filter or high-dimensional Hermite decision. Use the analytical proof for that scope. Build Main twice with pdflatex, set Supplementary page counter to 99 and compile twice, merge using pdfunite.

## R31 (2026-12-12)
From the package root run `bash code/run_verification_r31.sh` (Python and SymPy; versions recorded in `certificates/r31_exact.json`). The full 49-dimensional qubit test is specialized at t=1 modulo 101; the four ordered-field examples use degree-four regularization, not the full degree-eight multivariate algorithm. The local execution log and incomplete 200-second attempt are retained. The Main proof gives the general degree-eight, generic separating-tilt and exact decision algorithm; its high-dimensional execution remains unimplemented/unverified. The sector regression checks roots through d=500, inherited d=7 quartics, and all four inherited cyclic d=8 vectors. No external solver or new hardware experiment was used.

## R32 (2026-12-13)
From the package root, `bash code/run_verification_r32.sh` runs the full finite rational qubit and odd-dimensional cyclotomic regressions, generating `certificates/r32_exact.json`. Runtime is hardware dependent; the recorded wall-time field is informational, not a deterministic certificate field. The initial type error and corrected replay are preserved in `logs/R32_INITIAL_TYPE_ERROR.txt` and `logs/R32_LOCAL_REPLAY.txt`. This is local Python/SymPy exact arithmetic; no specialized external solver. Compile Main.tex twice, then Supplementary.tex twice, and concatenate the two PDFs in that order. The supplement starts at page 106. `sha256sum -c SHA256SUMS.txt` checks packaged bytes before a new run (the timing field may change on replay).
