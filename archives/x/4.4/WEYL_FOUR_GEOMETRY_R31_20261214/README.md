# Weyl Semimetals — R20 cumulative research package

**Author:** Han Jae Jun (Chungnam National University)  
**Updated:** 2026-11-25 KST  
**Main artifact:** `paper.pdf` — 95 A4 portrait pages; `paper.tex` complete LaTeX R1–R20.

## Newly closed R15 results

An exact Hermitian-part bound for exponentially weighted one-particle propagators sharpens R14's directional finite-time lattice-path growth `exp(kappa)` to `sinh(kappa)` in the generator exponent. Optimizing the axial weight gives an explicit Chernoff light-cone tail. Applying the weight to distance from an **entire initial occupied subspace** gives an exterior-onsite-independent finite-domain cutoff certificate, which lifts exactly to finite-particle/quasi-free one-particle density trace norm and physical longitudinal-current expectation errors.

At R=3 and T=0.14 hbar/t, evaluated at explicit kappa=2.43, the old bound 0.28965102 tightens to 0.00613453 (47.2x). This is a certified mathematical comparison, not a physical efficiency claim.

## Reproduce from package root

```bash
python -m pip install -r requirements.txt
python code/r15_sharp_causal_slater.py
latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex
```

R15 code writes `data/r15_verification.json`, `data/r15_boundary_certificates.csv`, and `figures/r15_sharp_cutoff_and_slater.png`. It runs independent four-case weighted-generator checks and eight piecewise-driven truncated-state/quasi-free current checks; all pass. Existing prior scientific files are preserved byte-for-byte (95 exact comparisons).

`STATUS.md` is the explicit theorem-domain and proof ledger. `MANIFEST.sha256` lists hashes of every shipped file apart from itself. Sibling ZIP hash in `WEYL_FOUR_GEOMETRY_R15_20261121_ZIP_SHA256.txt`.

## Scope

These results apply to finite open one-particle Weyl lattices and finite-support noninteracting many-fermion initial states at finite time. They are not an unrestricted theorem for dc Kubo conductivity or universal longitudinal magnetoresistance.

R16: added Section R16 in paper.tex, local-current finite-sea theorem and verification script code/r16_local_filled_sea.py.

R17: run `python code/r17_thermal_buffer.py` for the four thermal and four driven checks. Compile `paper.tex` twice with pdflatex.


## R18 reproduction

```bash
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python code/r18_three_limits.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

The new code writes `data/r18_verification.json`. Theorems in Sec. R18 establish the zero-temperature Kubo measure for all nonzero Gaussian strengths, a direct eigenvector-resolved localization interface and zero-temperature localized dc, clean positive Drude weight and a controlled joint weak-disorder/low-frequency limit, and a thermodynamic node-window axial pumping coefficient in a joint weak-disorder/adiabatic limit. Fixed-positive-disorder metallic dc and unrestricted axial magnetotransport remain open. See STATUS.md for exact limit orders, correction history and numerical scope. The complete source and all earlier code/data/figures are retained. The package manifest excludes itself.


## R19 reproduction (2026-11-25 KST)

Authoritative cumulative manuscript: `paper.pdf`, 90 A4 portrait pages; source `paper.tex`.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/r19_fixed_disorder.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
sha256sum -c MANIFEST.sha256
```

The reproducer writes `data/r19_verification.json` and executes 26 finite-matrix / scalar-kernel checks. The event configurations are deliberately constructed to validate deterministic inequalities; their Gaussian probability is separately calculated in logarithmic form. The new proofs give improved weak-disorder scaling, positive fixed-disorder finite-frequency optical mass, the necessary-and-sufficient dc/infrared/step equivalence, and fixed-disorder axial hold-time average. The exact open statements and limit orders are recorded in STATUS.md. The model and all earlier scientific assets remain unchanged; no fixed-disorder positive metallic dc or universal fixed-disorder adiabatic anomaly is asserted. The manifest covers every shipped file except itself. For hash verification run from this directory before recompiling or rerunning scripts, because regenerated PDF/JSON byte content may differ by software versions.


## R20: arbitrarily low-frequency absorption and localized gapless adiabatic response

For every fixed positive Gaussian variance, a tunable three-site longitudinal core and its fourteen-site Gaussian shell imply strictly positive optical mass in `[3b/(2*hbar),5b/(2*hbar)]` for every `0<b<=t/8`. In particular there is no positive optical gap at zero frequency. The lower bound is not linear in frequency and does not prove metallic dc.

In the R18 strict fractional-moment contraction sector, the Fermi projection admits two longitudinal gauge derivatives in trace L2. The first derivative has no zero Liouville atom and satisfies an explicit linear infrared spectral bound. A regularized commutator equation then proves localized gapless adiabatic convergence of the final density matrix to the instantaneous Fermi projection at O((t*T/hbar)^(-1/5)) for a fixed phase excursion and linear ramp. Every bounded axial excess, including the subsequent static hold mean, vanishes in this fixed-disorder localized limit.

Run `python code/r20_trimer_adiabatic.py` from the extracted package. The 24 floating-point checks use finite matrices and forced configurations, not measured data or thermodynamic numerical extrapolation. See `data/r20_verification.json` and `STATUS.md`. The weak-disorder fixed-sigma positive dc and delocalized adiabatic axial coefficient remain open.


## R21: Drude atom and fixed-disorder sharp ramp

`paper.pdf` is the single 98-page A4 cumulative manuscript. R21 proves a quantitative trace-norm upper envelope on the sharp fixed-disorder adiabatic excess in terms of the zero-temperature optical Drude atom, without assuming localization. Zero atom implies vanishing final excess; bounded Abel response gives an O(T^(-1/17)) rate. The existence of a positive finite dc coefficient at fixed weak disorder remains open, and no unconditional metallic-region Drude extinction is asserted.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/r21_drude_axial.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

The new reproducer writes `data/r21_verification.json` and runs 22 grouped checks. Verify the supplied manifest before recompiling or regenerating JSON. No obsolete PDF or ZIP is included in this package.

## R22: effective thermodynamic certificate and refined adiabatic estimate

The authoritative `paper.pdf` is 101 A4 portrait pages: main R1--R21 (98 pages) plus a 3-page R22 supplement. R22 gives an explicit all-fixed-positive-disorder open-block error for the sharp Abel conductivity, an independent-sample probability bound, a convergent absolute-error protocol, and a refined conditional adiabatic bound. The infinite protocol is a theorem, not an executed simulation; positive finite dc at fixed weak disorder and unconditional Drude extinction in the remaining regime are still open.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/r22_block_and_shells.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

R22's 31 grouped finite-matrix/scalar checks and exact rational exponents are stored in `data/r22_verification.json`. The checks are not interval-arithmetic certification or thermodynamic transport data. Use `sha256sum -c MANIFEST.sha256` before rebuilding. All earlier code, figures, data and reference-support files are preserved.

## R23: logarithmic boundary error and deterministic infrared certificates

The authoritative `paper.pdf` is 105 A4 portrait pages: main R1--R21 (98 pages), R22 supplement (3 pages), R23 supplement (4 pages). R23 improves expected bond-cut Fermi-projector trace-norm error to O(log L/L), reduces the block scale in the convergent protocol from 4k^6 to 4k^4, and proves a sample-free polynomial preparation/resolvent residual certificate for the original infinite Gaussian ensemble. The exact low-degree current moments and invariant-current residual are computed by finite closed-walk expansion. This is not a proof that the sharp Drude atom vanishes at fixed weak disorder or that a positive finite dc coefficient exists.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/r23_gaussian_moment_certificate.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

`data/r23_verification.json` records 27 grouped checks, including exact rational Gaussian walk moments and independent finite-matrix/scalar consistency tests. The deterministic fixed-b arbitrary-accuracy theorem is analytic; no high-degree infrared sequence or external solver has been run. Verify `sha256sum -c MANIFEST.sha256` before rebuilding. The inherited main text and scientific/support files are retained.

## R24: Hermite moments and energy-integrated ballistic sum rules

The authoritative `paper.pdf` contains 109 A4 portrait pages (main 98, supplements 11). R24 extends the current moments from fourth through twelfth order by exact Gaussian-integer Hermite recursion, computes three optimal even-polynomial corrector bounds with rational arithmetic, and proves the weighted energy-integral optical identity including the Drude atom, plus the integrated displacement identity. The fixed weak-disorder sharp dc limit at chemical potential zero remains open. The original physical Hamiltonian has not been changed.

Reproduce from this directory:

```sh
python code/r24_hermite_moments.py --order 6
python code/r24_independent_checks.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
sha256sum -c MANIFEST.sha256
```

The verification JSON files record rational coefficients and residuals and all 56 exact pointwise kernel comparisons and eight scalar numerical checks. Re-running a numerical script can change runtime metadata and thus its data hash. Verify distributed hashes before re-running. No external solver or GitHub Actions run was required. The newly added mathematical identities do not identify the remaining fixed-disorder dc value. The inherited main and prior supplements are retained, not independently re-proved in full.

## R25 cumulative authority — 2026-12-01 KST

`paper.pdf` (113 A4 portrait pages) and `paper.tex` contain the retained 98-page main text and all supplements through R25. The first 109 pages' extracted text agrees with R24. R25 proves a two-layer resonance with a smaller sufficient Gaussian exponential cost, improves the exact invariant-current variational bounds using noncommuting hopping/disorder words, and derives a pointwise joint-energy infrared criterion including possible sharp Drude accumulation. The remaining fixed weak-disorder dc and unconditional Drude-extinction assertions are OPEN.

Reproduce the R25 calculations from the package root:

```bash
OPENBLAS_NUM_THREADS=1 python code/r25_double_shell.py
OPENBLAS_NUM_THREADS=1 python code/r25_correctors.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

The double-shell output is `data/r25_double_shell.json` (four forced finite configurations, not sampled probabilities). The exact corrector output is `data/r25_correctors.json`; coefficients are in the scaled integer Hermite basis specified in the source. The exact reconstructed residual and normal equations are checked separately. See `STATUS.md` for scope and limitations. No external professional solver was needed.

### R26 (2026-12-01 KST)

Cumulative 117-page English A4 manuscript: original 98-page main text and 19 pages of supplements. R26 gives a constructive arbitrary-even-distance two-endpoint Schur resonance in the original Weyl Hamiltonian, a sub-power Gaussian exponential absorption lower bound, an almost-sure rare-clean-cube obstruction to operator-norm correctors, and a pointwise infrared tangent-measure criterion with abstract diagnostic examples. The positive fixed-weak-disorder dc coefficient, trace-L2 invariant-current extinction, and sharp atom at zero remain open. Reproduce the new checks from the package root with `python code/r26_resonance_checks.py`; the result is `data/r26_verification.json`. Exact paths use inherited Gaussian-integer matrix arithmetic; rational constants use `Fraction`. Scalar quadrature and clean Bloch checks use NumPy/SciPy. No external solver or GitHub run was needed. All new results and limitations are in Supplement R26 and STATUS.md.

### R27 (2026-12-02 KST)
The cumulative PDF contains 121 A4 pages (original 98-page main text and cumulative supplements). R27 adds marked-forward-step path counting with linear barrier height and a polynomial-logarithmic rare-absorption bound; direct expected joint-current rectangle approximation; a Gaussian Liouville heat-filter certificate; and an exact same-side energy formula for the sharp pointwise Drude atom. These results do not prove the three remaining fixed weak-disorder targets. Run `OPENBLAS_NUM_THREADS=1 python code/r27_infrared_certificates.py` from the extracted package. Results and environment versions are recorded in `data/r27_verification.json`. The run verifies 15 exact arithmetic groups, 36 finite-matrix groups and 4 abstract scalar diagnostics. No external solver or GitHub run was used. Compile `paper.tex` from the package directory with pdflatex (multiple passes for references). Verify files using `sha256sum -c MANIFEST.sha256`. Earlier scientific/support files are preserved byte-for-byte; updated manuscript, PDF and ledgers are intentional changes.

## R28 (2026-12-09 KST)
Adds Section 39 (pages 122--125), trace-linear rectangle comparison, Gaussian one-cube concentration for infrared rectangles, heat filter and sharp Abel response, the finite-size obstruction and a sharp-atom regularity theorem. Main 98 pages + Supplement 27 pages. Run `python code/r28_gaussian_single_cube.py` to regenerate `data/r28_verification.json` (160 finite/scalar checks). Compile `paper.tex` three times with pdflatex from the package root. Earlier scientific files are preserved; all earlier claims retain their own scope. Fixed weak-disorder dc, global J=0 and sharp m(0)=0 remain OPEN. No external solver or upload was used. The reported theoretical site allocations were not actually allocated.

R29: see Supplement R29 and code/r29_optical_corrector.py (run from package root).

## R30 (2026-12-13 KST): self-avoiding localization and integrated transport lower envelope

The original two-orbital Gaussian Weyl model is retained. The rank-two Gaussian inverse fractional moment improves to 2^p G_p/s^p; the exact eight-step direction-weighted path majorant gives a rationally certified sufficient localization condition s >= 66. Under this condition the sharp dc and atom vanish at every Fermi energy and the trace-L2 invariant current vanishes. The proof retains the inherited thermodynamic optical-measure and adiabatic interfaces and repeats the localization handoff. An independent clean finite-range commuting trial gives Q_b >= (16/25)b^2/(b^2+2s^2) for all positive s,b and the corresponding energy-integrated Abel lower bound. It does not prove positive pointwise dc or Drude extinction at fixed weak disorder. The 66 threshold is sufficient, not optimal or a measured phase boundary.

Reproduce with `python code/r30_saw_and_transport.py` from the project root. This uses exact Python integer/Fraction arithmetic and NumPy/SciPy for finite matrix checks; no external solver or GitHub run. Output: `data/r30_verification.json`. The added four pages follow the inherited 126-page PDF, keeping all inherited page texts unchanged. The first 98 pages remain the Main; the combined document has 130 A4 portrait pages. Earlier theorems are preserved but not exhaustively re-certified. No device implementation or external upload is claimed.

## R31 (2026-12-14 KST): linear-scale pointwise transport comparison

The original R30 archive was SHA-256 verified and all of its internal manifest entries verified before extraction. The four-page R31 supplement is appended to the prior 130-page cumulative manuscript, for a single 134-page A4 PDF. The R31 clean straddling-transition gap is an exact rational sufficient bound, not a global spectral gap. The deterministic Gaussian commutator-cost identity yields a pointwise joint-limit improvement from s=o(b^2) to s=o(b), the sharp low-frequency optical-window limit, an atom upper certificate, and a two-sided global current-filter envelope. The improved commuting trial has squared-norm lower bound 377/586; the current window lower bound is 503/1758.

Reproduce from this directory:

```sh
python code/r31_linear_scale.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
sha256sum -c MANIFEST.sha256
```

The checksum step verifies the distributed originals before rerunning the compiler (recompilation can change PDF metadata and regenerating verification JSON can change numerical output or environment metadata). See `data/r31_verification.json`, `logs/r31_run.log`, `logs/r31_latex.log` and `data/r31_pdf_audit.json` for executed evidence. The exact rational proof is separate from ordinary floating-point consistency checks: 4096 sampled original Bloch blocks and 24 finite periodic-matrix groups. No interval eigenvalue certificate, physical device simulation, GitHub run, or external upload occurred. The prior 134 non-edited scientific/support files are unchanged; earlier proofs have not been comprehensively re-certified. The three fixed-weak-disorder limiting claims are still OPEN. No fixed positive disorder dc result follows by taking s=o(b).
