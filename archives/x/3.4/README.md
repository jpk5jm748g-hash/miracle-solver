# QET R10 — 14 December 2026 (KST)

Current authority: `main.pdf` (71 A4 pages, 29 references), `main.tex` and appended `r10sections.tex`. **GLOBAL NOT CLOSED**. The original isolated mixed-field Ising chain is retained. No stochastic replacement is used for R10's theorems or calculations.

## Reproduce and audit R10

Run from the extracted archive:

```sh
sha256sum -c SHA256SUMS.txt
python soft_modes_r10.py
python check_soft_modes_r10.py
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python drude_r10.py --check
python joint_drude_r10.py bitmask
python joint_drude_r10.py tuple
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

Check the archive hashes before running scripts: regenerating logs or PDFs can change byte hashes. To regenerate the numerical proposal rather than check it, omit `--check`; floating results may vary by runtime. The supplied exact coefficient vector and joint rational certificate do not rely on the optimizer's accuracy. `drude_r10_attempt1.py` and `drude_r10_attempt1.log` are historical provenance of the rejected warm-start proposal; do not run the historical script in the authority folder. The first proposal failed the strict R8 comparison before saving its trial vector or scalar bound; those unsaved values are not recoverable from its log. The second proposal and both independent exact joint certificates are retained. `soft_modes_r10.json` / CSV store the integer Gram sums for eleven sizes; `independent_soft_modes_r10.json` stores two full-commutator cross-checks. `verification_r10.json` summarizes actual runs. `SHA256SUMS_R9_input.txt` is the prior manifest, not the new authority manifest.

The new exact bound is strictly below 0.699113048. The soft-mode construction proves essential zero spectrum in the full reflection-odd fluctuation sector and nonuniformity of support-dependent relaxation. The local energy measure has a low-frequency lower bound, not a proof of DC current diffusion. The exact current cyclic spectral problem, the diagonal limit and isolated Gibbs hydrodynamics are unresolved. R7 logical blueprint and all earlier data retained. No GitHub or Deepnote execution, external publication, hardware implementation or literature-priority assertion.

---
## Retained R9 and earlier README

# QET R9 — 13 December 2026 (KST)

Current authority: `main.pdf` (66 A4 pages, 28 references) and `main.tex`, with `r9sections.tex` appended. R1–R8 analytical material and data retained. **GLOBAL NOT CLOSED**.

Reproduce the finite-span proposals and independently check exact fractions:

```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify_r9.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check_r9.py
```

The first script uses local SciPy LSMR only to propose trial coefficients; integer/rational arithmetic certifies the stored lower and upper bounds. The second script can verify `trials_r9.json` without reoptimizing. `resolvent_r9.csv` contains the 16 exact gaps and endpoints, and `verification_r9.json` records input preservation, environment, and exact interval improvements. `verify_r9.log` and `check_r9.log` retain output. Finite-rate response at zero momentum is K; nonzero momentum rows report M/p. Raw bounds and gaps for K are also provided. No GitHub or Deepnote run; no external publication. To rebuild, run pdflatex three times. Verify the current archive with `sha256sum -c SHA256SUMS.txt`. `SHA256SUMS_R8_input.txt` is historical provenance. R7 logical device blueprint is retained, no new physical implementation.

---
## Retained R8 and earlier README

# QET R8 — 12 December 2026 (KST)

Current authority: `main.pdf` (60 A4 pages, 28 references) and `main.tex`, including R1–R7 and new `r8sections.tex`. **GLOBAL NOT CLOSED.**

## Reproduce R8

From the extracted directory, using Python 3 (standard library for R8):

```
python verify_r8.py
python check_r8.py
python edge_r8.py
```

The code uses retained integer Pauli helpers in `check_r5.py`, `verify_r2.py`, `verify_r4.py`. The R7 stored trial is the exact base certificate; the independent correction check uses that base value and independently computes the change. The retained `check_drude_r7.py` can independently recompute the full R7 residual if desired. `verify_r8.log`, `check_r8.log`, `edge_r8.log` preserve R8 outputs. `drude_r8.json` stores all correction coefficients and the exact result. `verification_r8.json` stores the independent finite checks. `edge_r8.json` stores 36 exact half-line identities. No external solver or public repository was used.

Build the cumulative article from this directory with `pdflatex -interaction=nonstopmode -halt-on-error main.tex` (three passes for cross-references). The current manifest is `SHA256SUMS.txt`. `SHA256SUMS_R7_input.txt` records the original verified R7 input; its entries for the three updated authority/ledger files and PDF are historical, not the current checksums. No nested historical ZIP or duplicate full PDF is included. R7 device logic design remains in section 39 (see TOC). R8 adds no new device and makes no physical implementation claim.

## R8 actual achievements

- Exact bounded Bloch-fibre difference `||A(k)-A(0)|| = 4|sin(k/2)|`, with rigorous rank-two compression bound and a one-sided residual criterion for a uniform Fourier bridge.
- All-frequency quantitative exclusion of strictly finite-support local eigenoperators; a local mixing equivalence and explicit half-line quasi-local zero-mode counterexample (separate model).
- 400 integer correction directions, four sweeps, span up to 11. Exact Drude upper bound 34955697292764562611/50000000000000000000 < 0.699113946. 12,288 Pauli-word anchor checks, 16 exact modular ranks and 36 exact edge identities passed.
- Unresolved: actual mixed-field chain's Drude atom, positive finite DC conductivity, uniform diffusive memory, local mixing, nonlinear isolated hydrodynamics. No full proof or literature priority certification.

---
## Retained earlier README

# QET R7 SLIM CUMULATIVE — 2026-12-09 KST

Current authority: `main.pdf` (55 A4 pages), `main.tex`, `r7sections.tex`. All previous analytical sections and numerical data are retained. Original isolated mixed-field Ising transport remains NOT CLOSED; the new specified interacting-cell Markov exchange model has proved finite-marginal Gibbs/Fourier hydrodynamics. See STATUS.md.

Reproduce R7 locally (Python 3.13.5, NumPy/SciPy versions recorded in results):

```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python drude_r7.py --check
OPENBLAS_NUM_THREADS=1 python check_drude_r7.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify_r7.py
```

`python drude_r7.py` repeats the floating sparse LSMR trial proposal and exact certificate generation; the stored certificate is independently verifiable without rerunning optimization. Trial generation can vary between environments. `verify_r7.py` uses exact integer/rational checks except the explicitly floating `expm_multiply` pair-process illustration. The proof of its upper bound is analytical. See `drude_r7.log`, `check_drude_r7.log`, `verify_r7.log`, `drude_r7.json`, `independent_drude_r7.json`, `verification_r7.json`, `boundary_r7.csv`, `stirring_r7.csv`. No external solver run was needed. To compile, execute `pdflatex -interaction=nonstopmode -halt-on-error main.tex` three times. Integrity: `sha256sum -c SHA256SUMS.txt`.

## Historical README (retained)

# QET R4 — SLIM CUMULATIVE

Universal Structural Laws of Quantum Many-Body Energy Transport

Single authority manuscript: `main.pdf` (39 A4 portrait pages) and complete `main.tex` with `r3tables.tex` and `r4sections.tex`. R1 mathematical sections and results are retained within the current source; the old authority PDF is not duplicated. All R2 and R3 results are stated at their actual scope. Global status remains NOT CLOSED.

## Reproduction

Python 3.10+ with NumPy, SciPy and Matplotlib, and a standard pdfLaTeX installation. Run in this directory:

```
python verify.py
python verify_r2.py
python verify_ring.py
OPENBLAS_NUM_THREADS=1 python verify_r3.py
OPENBLAS_NUM_THREADS=1 python extend_r3.py
python check_r3.py
python make_r3_tables.py
python verify_r4.py
OPENBLAS_NUM_THREADS=1 python drude_r4.py
python check_r4.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

R1 `verify.py` reproduces exact rational low-order algebra, finite-matrix estimates and retained plots. R2 `verify_r2.py` computes exact thermodynamic integer Pauli translation-orbit moments, rational variational bounds, Drude upper bounds and exact counterexample checks. `verify_ring.py` independently checks all 11 moments on a 26-site ring using exact bitmask Pauli algebra, after `verify_r2.py`. Floating-point decimals and plotting do not define the certificates: exact rational strings in `abel_r2.csv` and `drude_r2.csv` do.

## Contents and limitations

- `moments.csv`, `abel.csv`, `verification.json`, `bounds.pdf`, `correlations.pdf`: R1 retained evidence.
- `moments_r2.csv`, `abel_r2.csv`, `drude_r2.csv`, `verification_r2.json`, `ring_verification.json`, `hierarchy.pdf`: R2 evidence.
- `deepnote_status.json`: external execution attempt; no successful run, local exact calculations only.
- `STATUS.md`: exact proof scopes and unresolved obligations.
- `SHA256SUMS.txt`: integrity of every other file in this directory. Verify with `sha256sum -c SHA256SUMS.txt` or `shasum -a 256 -c SHA256SUMS.txt`.

No experiment, independent peer review, guaranteed external computation, or generic isolated DC solution is represented. The high-temperature Gibbs theorem is cited as a literature input, not claimed as original. The moment inequalities are related to classical quadrature/moment theory; priority is not established.

## R3
R3 adds the 36th-order moment hierarchy, exact local residual trials through span eight, a standard-library-only independent checker, exact positive truncated Stieltjes extensions, projected-memory residual bounds and Gaussian averaging. Run `python check_r3.py` directly on the stored trial coefficients to check 77 exact rational bounds and all 19 moments without SciPy. `verify_r3.py` and `extend_r3.py` use NumPy and SciPy only to propose trial coefficients; rerunning the search can yield slightly different valid rational bounds on a different platform. The authoritative stored coefficients and checker determine the published bounds. `make_r3_tables.py` regenerates the figure and LaTeX table from the stored exact values. No GitHub execution was needed; no external result claimed.

## R4 — 1 December 2026 KST

- `r4sections.tex`: five theorems and one proposition, proofs, numerical data, limitations. DC/second-moment equivalence, exact corrector and critical corrector scaling, nonzero-momentum projected moments and fixed-degree obstruction, invariant-ensemble local typicality.
- `verify_r4.py`, `verification_r4.json`, `memory_r4.csv`: integer-pair Pauli algebra at five rational phases; 38th-order density and 36th-order projected-memory moments, 135 exact rational bound pairs.
- `drude_r4.py`, `drude_r4.json`: local span-nine sparse trial search and stored rational coefficients. The floating solver is only a proposal generator; numerical solver tolerance is not a proof.
- `check_r4.py`, `independent_r4.json`: independent bitmask multiplication, distinct tail recurrence, exact rational residual evaluation, 9 strict Gram positivity checks, span-nine Drude check. To verify stored R4 data without NumPy or SciPy, run `python check_r4.py` directly. The exact linear-system utility in `verify_r2.py` is shared; multiplication and recurrence are independent.
- The R3 fixed-rate bounds remain unchanged, while the Drude mass upper certificate improves to 37582350394206640141/50000000000000000000. The diagonal limit remains open. No external solver run, GitHub commit or publication is claimed.

## R5 — 2 December 2026 KST

Run `python verify_r5.py` and `python check_r5.py` in the extracted archive (standard-library arithmetic; verify_r2.py provides exact helpers), then compile main.tex three times with pdfLaTeX. The independent checker uses bitmask Pauli algebra, Hankel determinants and rational stiffness solves. `r5sections.tex` contains the complete new proofs. `moments_r5.csv`, `string_r5.csv`, `string_bounds_r5.csv`, `verification_r5.json`, `independent_r5.json`, `joint_drude_r5.json` store exact rational certificates. The joint residual uses the preserved drude_r4.json coefficients; its SHA-256 is recorded. No model-specific infinite-tail or generic isolated nonlinear Fourier theorem is claimed. The sole current authority PDF is main.pdf.

## R6 — 2 December 2026 KST

The latest authority manuscript is `main.pdf` (English, A4, 49 pages); its source is `main.tex` including `r6sections.tex`. R5 source/data and earlier proof sections are retained in this cumulative archive, with only the authority manuscript, README, STATUS and manifest updated. To reproduce the new exact calculations:

```sh
python moments_r6.py
python check_moments_r6.py
python verify_r6.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
sha256sum -c SHA256SUMS.txt
```

The integer bitmask and independent word implementations certify 25 moments through order 48. `abel_r6.csv` contains eight exact rational Krylov brackets checked by polynomial and stiffness methods; earlier stronger local trial brackets remain authoritative where tighter. `diagonal_r6.csv` and `verification_r6.json` contain rational checks of synthetic spectral tails and moving-defect constructions, not physical spin-Hamiltonian simulations. The analytic infinite-tail and local relaxation proofs are in the manuscript. No external solver or GitHub execution was performed. The actual Ising DC response and isolated hydrodynamics remain open.
