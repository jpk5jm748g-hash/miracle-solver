# Quantum cascade laser R2 (2026-11-26 KST)

Cumulative R1 + R2, R2 authority manuscript (superseded by the R3 32-page A4 main.pdf), source `main.tex` + `r2_sections.tex`, nominal mid-IR/THz design sheet, extended to three pages in R3. R1 data/code retained because the R2 certificate refers to the R1 reduced model. No obsolete R1 archive or duplicate authority PDF included.

Reproduction (Python 3, from this directory):
```
python -m pip install -r requirements.txt
python code/qcl.py
python code/r2.py
python code/certify.py
python code/interfaces.py
python code/verify_r2.py
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode design_sheet.tex
```
`code/certify.py` uses exact rational root isolation and interval Horner evaluation for the fixed binary64-rationalized R1 inputs; the JSON contains exact fractions. `code/r2.py` evaluates fixed-occupation periodic Hartree, thermal LO, elastic finite NEGF, slab modes, sensitivity and continuous-loss numerical candidates. `code/interfaces.py` computes selected scattering matrix elements and the integrated reduced thermal grid. These are separately scoped benchmarks, not a validated full-device simulation. `code/verify_r2.py` checks the generated tables and exact certificate. The Hartree calculation is not a driven self-consistent NEGF-Poisson solution; the NEGF model is finite, elastic, and independent. The integrated thermal grid only evaluates one bracketed root per tuple. All input material, confinement, scattering, package and fabrication assumptions are documented in the paper and code.

Run `sha256sum -c SHA256SUMS` before regeneration; numerical reproducibility across different dependency versions is not a guarantee of byte-identical figure metadata. See STATUS.txt for exact open interfaces.

## R3 (27 November 2026 KST)
R3 replaces the authority manuscript and design sheet; all R1/R2 source and data are retained. R3 code uses local Python/SciPy/SymPy, not external solvers or Google Drive. From package root, after reproducing the R1/R2 commands above:
```
python code/r3.py
python code/r3_extend.py
python code/r3_negf.py
python code/r3_thermal.py
python code/r3_opt.py
python code/r3_coupled.py
python code/r3_figures.py
python code/verify_r3.py
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode design_sheet.tex
```
Run r3.py before r3_extend.py (the latter appends six domain tests). `r3_transport.json` contains the 13 executed transport results, `r3_opt_cases.json` contains the four full edge tables used for the exact frozen-model certificate. The earlier stored transport JSON was generated before adding edge-table export to r3.py; reproducing will also export those tables, without changing the physical model. `r3_opt.json` contains exact rational certificates for 16 cases. `r3_coupled.json` records 20 fixed-design heat residual tests. The local projected SCBA is separate from the secular transport network. It does not compute a full device's in-plane momentum distribution or all scattering and contact self-energies. R3's thermal block and optical guide are declared ideal boundary models. The exact analytical tail bound is evaluated with ordinary floating point, not directed rounding. No device or reliability data were measured, and no manufacture-ready specification is claimed.

## R4 (28 November 2026 KST; current authority)
R4 preserves the R1--R3 source/data and replaces the authority PDF and design sheet. All R4 runs used local Python/SciPy/SymPy/Fraction; no external solver was invoked. If an external execution is needed in a subsequent study, Deepnote is the designated environment. From the package root, after verifying the archive and reproducing or retaining the R3 kinetic nodes:
```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python code/r4_bias.py
python code/r4_thermal_design.py
python code/r4_continuous.py
python code/r4_feedback.py
python code/r4_pauli.py
python code/r4_modes.py
python code/r4_reliability.py
python code/r4_collisions.py
python code/r4_figures.py
python code/verify_r4.py
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode design_sheet.tex
```
The exact certificate treats the *binary64 frozen node coefficients* as exact fractions. It bounds the declared restricted robust optimization, not physical material uncertainty or continuous geometry. The independent stimulated and Pauli branches are numerical calculations on different closures; neither transfers the exact interval certificate to full device physics. In R4 feedback the interface loop covers the entire domain, whereas the historical R3 roughness loop covered seven repeats even for a nine-period domain. Stored R3 coefficients remain unchanged for exact reproducibility. Read STATUS.txt for unresolved theory and modeling assumptions. R4 does not add measured data or claim a manufacture-ready device.

## R5 (30 November 2026 KST; current authority)
R5 retains all R1--R4 sources and numerical records, replaces the current main/design PDFs, and adds the following independently scoped analyses. In the package root:

```sh
OPENBLAS_NUM_THREADS=1 python code/r5_bias.py
OPENBLAS_NUM_THREADS=1 python code/r5_mid.py
OPENBLAS_NUM_THREADS=1 python code/r5_mid_fine.py
OPENBLAS_NUM_THREADS=1 python code/r5_ports.py
OPENBLAS_NUM_THREADS=1 python code/r5_negf.py
OPENBLAS_NUM_THREADS=1 python code/r5_robust.py
OPENBLAS_NUM_THREADS=1 python code/r5_opt.py
OPENBLAS_NUM_THREADS=1 python code/verify_r5.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error design_sheet.tex
sha256sum -c SHA256SUMS
```
The directed-rate certificate is verified directly with exact rational arithmetic; the continuous geometry enclosure is reproduced by rerunning the deterministic interval branch-and-bound. Logs are in `logs/r5/`. Runtime is local, not GitHub Actions. Private GitHub repository metadata access was confirmed (read-only query); no private research data were transmitted, no remote commit or workflow was created, and no external solver was invoked. The full physical problem needs validated material/contact, electromagnetic, thermal and process inputs, beyond the finite projected and frozen models. The archived results do not represent experimental data. See STATUS for exact limits and failure cases.

## R6 (1 December 2026 KST; superseded by R7)
R6 retains the R1--R5 code and numerical records and replaces the authority PDF and design sheet. Verify the supplied manifest before reproducing; all new computations are local. From the package root:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python code/r6_response.py
python code/r6_coulomb.py
python code/r6_maxwell.py
python code/r6_stability.py
python code/r6_midthermal.py
python code/r6_thermal_cert.py
python code/r6_bounds.py
python code/r6_figures.py
python code/verify_r6.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error design_sheet.tex
```
The 18-node mid-IR continuation is the slowest new calculation. The independent verifier checks stored exact Lyapunov matrices by Sylvester's criterion and thermal rational roots directly; numerical diagnostics are checked against stated tolerances. Reproduction regenerates the numeric records and figures, so the original byte-level manifest is intended for pre-reproduction verification, not for comparing newly generated PDFs. The finite two-energy response is absorptive at the tested frequencies; it does not establish positive gain. The Coulomb graph preserves rounded discrete energy, not the unrounded physical energy. The planar conductor model has ideal lateral walls. The stability and cooling certificates concern separate declared reduced models. No external professional solver job was launched; no private research inputs were sent to a public repository. No material measurement or mission-life observation was generated. See STATUS.txt and Section 34 of the current manuscript for exact scopes.

## R7 (1 December 2026 KST; current authority)
R7 retains all R1--R6 scientific sources, numerical records and figures. The single current manuscript and design-sheet PDFs supersede their R6 versions. Section 35 documents the charge-neutral, voltage-matched projected model, lossy scalar port model, auxiliary-inclusive affine-surrogate optimization and design-selection-safe qualification theorem. It is not a full-device gain, lifetime or fabrication certificate.

From the archive root, with the R6 archived data present:
```sh
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python code/r7_audit.py
python code/r7_neutral.py
python code/r7_ports.py
python code/r7_system.py
python code/r7_figures.py
python code/verify_r7.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error design_sheet.tex
```
R7 calculation versions: Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, matplotlib 3.10.8. The archived `r7_system.json` includes exact rational bounds and the complete endpoint/stationary candidate list. `verify_r7.py` checks the stored outputs; reproducing the primary programs is necessary to regenerate them. R7 uses local ordinary numerical/analytic code only. The GitHub public repository was inspected; no workflow run, external solver result, research upload or material measurement is claimed. The original and final checksum manifests are for byte-integrity, not evidence of physical correctness.

## R8 current authority | 2026-12-02 KST

The cumulative package retains R1--R7 source/data and the latest R8 main and design PDFs. The new response study fixes longitudinal mode count and contact parameters across energy grids; the gauge test transforms sample and leads together. The two completed grids are 961 and 1921 nodes; the 3841-node compact attempt did not return a completed result. The new robust optimization uses prescribed simultaneous error boxes, not measured model errors. The periodic heat slab solves the specified nonuniform source exactly but uses frozen archived heat, not a coupled device temperature.

Reproduce from the package root (Python/NumPy/SciPy/SymPy; no specialist external solver required for these declared tests):

```sh
python code/r8_response.py --div 32
python code/r8_response.py --div 64
python code/r8_robust.py
python code/r8_spatial.py
python code/r8_figures.py
python code/verify_r7.py
python code/verify_r8.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error design_sheet.tex
sha256sum -c SHA256SUMS   # run on the delivered archive before regenerating files
```

Completed response samples and logs are saved. Floating-point regeneration can change last digits; exact rational certificates are tied to archived decimal node values. The optional `--div 128 --compact` is NOT a completed result. No unpublished data were sent to GitHub; no external execution claimed. Full-device NEGF/Maxwell and the physical global optimum remain OPEN. See STATUS and section R8 for the precise assumptions and missing interfaces.

## R9 (3 December 2026 KST)
R8 input authority: SHA-256-verified cumulative ZIP, including the 3841-node compact result that the contemporary R8 status excluded. `verify_r8.py` passes with three grids and 45 archived response records. R9 corrects the historical discrepancy in the manuscript without discarding any archived numerical data. The separately delivered R8 PDF has a different binary hash but identical extracted manuscript text; the ZIP is the selected input authority.

Run from the archive directory with the dependencies in `requirements.txt`:

```sh
python code/verify_r8.py
python code/r9_response.py --div 32
python code/r9_response.py --div 64
python code/r9_thermal.py
python code/r9_loss.py
python code/r9_tolerance.py
python code/r9_robust.py
python code/verify_r9.py
python code/r9_figures.py
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error design_sheet.tex
sha256sum -c SHA256SUMS  # verify the original delivered files BEFORE regenerating
```

The R9 response tests prescribe AC lead amplitudes and evaluate terminal-inclusive work; the normalized work is not a calibrated optical material gain. The spatial surrogate uses archived mid-IR local power and current interpolation with Robin heat removal. The exact WPE certificate maximizes a conservative lower bound, not the true WPE. Geometry optimization uses the PEC single-transverse-mode cutoff and first-order conductor loss only; it does not model actual open facets, parasitics, or measured device survival. The new thermal parameters and tolerance boxes are engineering assumptions, not process measurements. No external professional solver or remote uploads were performed. Deepnote was not used.

## R10 (3 December 2026 KST; current engineering review authority)
Read `fabrication/PROCESS_TRAVELER.md` before interpreting layouts. `fabrication/design.json` is the review specification, `THz_epitaxy.csv` and `midIR_epitaxy.csv` give the full growth orders, `QCL_R10_review.gds` and `mask_rectangles.csv` give review geometry. Separate wafer/surface masks; no foundry DRC sign-off or released process. `main.pdf` is the 80-page cumulative manuscript, `design_sheet.pdf` the 14-page cumulative design sheet. R9 sidewall electrical defect corrected; R9 ideal cutoff not transferable. Six engineering test cells, no physical fabrication.

Reproduce from archive root (after verifying manifest; Python 3.13.5 / NumPy 2.3.5 / SciPy 1.17.0 used; earlier code and data remain intact):
```
python code/r10_fabrication.py
python code/r10_pulse_bound.py
python code/r10_ports_response.py 32
python code/r10_fullport.py 32
python code/r10_fullport.py 64
python code/verify_r9.py
python code/verify_r10.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error design_sheet.tex
```
R10 exact pulse comparison uses declared constant-property two-layer heat bounds; no proof these are calibrated real properties. The generalized optical/electrical response is not a physical modal gain or WPE. The scalar open-side guide is a screening benchmark, not a full-vector cavity. `external_solver/` contains an unexecuted manual GitHub workflow and passive PEC Meep input. No external computation or upload was performed, no private runner entitlement checked. See STATUS for release gates and remaining numerical and physical obligations. No fabrication order, performance or lifetime is certified.

## R11 (12 December 2026 KST; latest engineering review authority)
R10 archive hash and all 239 entries verified before extension. New exact independent passive-load global bounds and joint ellipsoid, uniform perturbation budgets, planar tolerance mask, and weighted source-localized pulse comparison. The R10 active layer and original mask remain unchanged. The R11 review variant is not qualified for manufacture; the changed metal must be re-simulated for actual optical characteristics. Reproduce from root:
```
python code/verify_r10.py
python code/r11_ports.py
python code/r11_design.py
python code/r11_interface.py
python code/verify_r11.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error design_sheet.tex
```
All three actual GitHub public Meep benchmark runs and downloaded artifacts are in `logs/r11/github/`. Run 3 passed the generic slab reference with explicit zero Bloch vector. No unpublished QCL geometry or data were uploaded; no private runner was used. No charge, full-device solver result, physical gain or actual manufacture is claimed. The original solver ZIPs, their SHA-256, exact workflow blobs and extracted raw numerical evidence are retained. The first apt failure artifact contains only an empty checksum manifest; its decisive runner-log excerpt is archived. Full runner provisioning logs are not duplicated locally. The public workflow specifies 90 days, local private template specifies 400 days; actual repository settings were not changed. See `STATUS.txt` and `fabrication/R11_PROCESS_ADDENDUM.md` for release gates and limitations. Do not confuse optimization gap with continuum or experimental error.

## R12 (2026-12-14 KST): constrained work interface and contact/driver gates

This is a cumulative engineering review archive, not a manufacturing release. Reproduce:

```bash
python code/r12_certify.py
python code/r12_localized.py 8 8  # completed coarse 241-node sensitivity; target rounds to 18 meV
python code/verify_r12.py
pdflatex main.tex && pdflatex main.tex
pdflatex design_sheet.tex
```

The 961-node localized-contact run was stopped without a converged result. The 1921-node follow-on was not started. The coarse completed iteration has an AC continuity defect and is not a conserving continuum optical calculation. The raw external solver artifact, exact public workflow and environment are in `logs/r12/github`. The full public runner log was committed in the public solver repo at bd215474e0de990df81ee80fc2538717f522be1e; container raw download was blocked. No confidential device inputs were uploaded. R11 GDSII and epitaxy are unchanged. The new blueprint adds center-fed current and driver gates; no new mask signoff. `STATUS.txt` records precise remaining obligations.
