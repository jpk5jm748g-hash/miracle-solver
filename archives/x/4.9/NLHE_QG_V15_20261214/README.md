# Exact Quantum-Geometric Bounds on the Nonlinear Hall Effect — V10 (cumulative)

**Han Jae Jun**, Chungnam National University, Republic of Korea  
**Research deliverable:** 30 November 2026 (KST)

`paper.pdf` is the **single cumulative 47-page A4 English paper**, not a supplement of changes only. `paper.tex` is its compilable LaTeX source.

## Certified results and executable evidence

- `certify.py`, `rational_certificate_N128.txt`: original 3D 128^3 exact-rational BCD enclosure, rerun in V2.
- `certify_fermi_surface.py`, `coarea_certificate_N1024.txt`: independent analytic coarea reduction and 2D 1024^2 exact-rational BCD enclosure.
- `certify_bulk_ratio.py`, `bulk_ratio_certificate.txt`: exact rational Hall/Drude conversion-factor bounds under positive scalar tau(k) in the specified RTA model.
- `verify_anisotropy.py`: symbolic identity check of the first-order anisotropic Corbino potential correction. The norm bound in the article follows from an analytic contraction proof.
- `optimize_probe.py`: rational log-series radius optimum bracket of the **ideal isotropic** Corbino benchmark.

## Other sources and numerical checks

- `run_checks.py`: noncertified finite-temperature volume and Fermi-surface BCD, projector, relaxation-Liouville and finite disorder-box numerical tests. Requires NumPy, SciPy and Matplotlib.
- `plot_v2.py`: regeneration of the two V2 illustrations; requires Matplotlib and NumPy.
- `numerical_checks.csv`, `zeroT_grid.csv`, `numerical_report.txt`: preserved independent V1 numerical checks.
- `fig_*.png`: original V1 figures plus V2 certified coarea interval and anisotropy correction figures. Each figure in `paper.pdf` has a caption.
- `STATUS.md`: detailed CLOSED / NOT CLOSED interface ledger.
- `SHA256SUMS`: file-level checksums of the slim archive's contents (excluding the manifest itself).

## Reproduce exact certificates

```sh
python certify.py 128
python certify_fermi_surface.py 1024
python certify_bulk_ratio.py
python optimize_probe.py
```

The first two require only the Python standard library. The exact bounds do not use floating point internally; printing float approximations is for display only.

To check anisotropy algebra:

```sh
python -m pip install sympy
python verify_anisotropy.py
```

To reproduce numerical figures or the noncertified comparison:

```sh
python -m pip install numpy scipy matplotlib
python plot_v2.py
python run_checks.py
```

To compile with a compatible TeX Live distribution:

```sh
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

**Scope:** the proof of sign robustness pertains to the anomalous-velocity term in a specified diagonal relaxation-time Boltzmann closure. No microscopic disorder-averaged full Kubo/vertex equivalence, distributed real contact computation, or material-specific global optimality has been established. These are explicitly NOT CLOSED.

## V3 cumulative extension

The single authoritative `paper.pdf` and `paper.tex` now include V1, V2 and V3. New exact theorems concern a conserving Gaussian Born collision operator and distributed local Robin contacts. Run:

```sh
python certify_sharp_ratio.py
python -m pip install numpy scipy sympy
OPENBLAS_NUM_THREADS=2 python verify_collision.py
python verify_robin.py
```

`sharp_ratio_certificate.txt` is exact rational output. `collision_checks.csv`, `collision_report.txt`, and the numerical lines of `robin_report.txt` are noncertified floating-point cross-checks. The symbolic Robin identities and determinant test are exact. The inherited V2 files are retained; their SHA-256 manifest was verified before updating the release. No actual material measurement, full quantum vertex theorem or global material optimization is claimed.

## V4 release (2026-11-25 KST)

The cumulative `paper.pdf` (20 A4 pages) includes the V1–V3 results and V4 metric/coordinate-shift, loop-phase, Wick intensity and finite switched microscopic response theorems. Reproduce V4 with `OPENBLAS_NUM_THREADS=1 python verify_v4.py > v4_report.txt`. Requires NumPy and SciPy; the geometric certificates use Python's standard-library exact Fraction arithmetic. `finite_kubo_v4.csv` records 256-draw Gaussian benchmarks, standard errors, conservative Hoeffding radii and independent gauge/Sylvester/polarization checks. These numerical means are not certified stationary dc conductivities. See `STATUS.md` for exact scope and open interfaces. Compile `paper.tex` twice with pdflatex; all referenced figures are included. Verify payload with `sha256sum -c SHA256SUMS`.

## V5 stationary microscopic devices (2026-11-26 KST)

`paper.pdf` is the cumulative 24-page manuscript; `paper.tex` is its source. The finite stationary open-device theorem, Gaussian Wick remainder, exponential locality, and rational gate-profile endpoint certificate are added to V1–V4. Run `OPENBLAS_NUM_THREADS=1 python verify_v5.py` for the independent exact rational endpoint verification and finite-bias numerical checks, `OPENBLAS_NUM_THREADS=1 python verify_gaussian_v5.py` for the floating-point Gaussian diagnostic, and `python plot_v5.py` for the figure. Python dependencies: numpy, scipy, matplotlib. `device_certificate_v5.json` contains exact rational endpoints. `STATUS.md` distinguishes the proved model-specific results from remaining bulk and material interfaces. Verify `sha256sum -c SHA256SUMS` before regenerating data. Compile with `pdflatex -interaction=nonstopmode paper.tex` twice.

## V6 cumulative release (2026-11-26 KST)
`paper.pdf` is the cumulative authority paper (28 A4 pages); `paper.tex` its source. V6 adds cut coercivity, random floating quadratic moments, deterministic Gaussian mean and positive-temperature clean endpoint bounds, finite-bias solution existence, full numerical fourth Wick coefficients, a decreasing-damping volume error schedule and a distinct strong-damping linear network/Robin limit. The original homogeneous bulk DC and nonlinear microscopic contact interfaces remain open. See `STATUS.md` for explicit scope and chosen model regimes.

New files: `verify_v6.py`, `certificate_v6.json`, `thermal_certificate_v6.json`, `wick_v6.csv`, `v6_report.txt`, `network_v6.py`, `network_v6.csv`, `network_v6_report.txt`, `v5_rerun_v6.txt`. Run the V5 verifier first to reproduce the endpoint fractions used in the V6 certificate; set `OPENBLAS_NUM_THREADS=1` for the numerical matrix scripts. The V6 fourth Wick values and strong-damping grid diagnostics are floating point; the endpoint and cut certificate comparisons are exact rational arithmetic. No proprietary or measured material data are included.

## V7 cumulative release (2026-11-27 KST)
`paper.pdf` is the authoritative 33-page manuscript, `paper.tex` is the complete cumulative source. In the V7 pass, the previous archive was checked by its internal SHA-256 manifest. New scripts and data:

```sh
OPENBLAS_NUM_THREADS=1 python verify_v7_bulk.py > v7_bulk_report.txt
OPENBLAS_NUM_THREADS=1 python verify_v7_device.py > v7_device_report.txt
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

Requires NumPy and SciPy. `clean_bulk_v7.csv`, `strong_damping_v7.csv` contain numerical cross-checks, not interval enclosures. `device_certificate_v7.json` includes exact Fraction endpoints and the full finite-bias center/residual data; `gate_weights_v7.csv` gives decimal displays and optimal terminal assignments per site. The rational device certificate checks the signs, global quadratic optimum and finite-bias solution enclosures. See `STATUS.md` for assumptions and three outstanding interfaces. No external solver or material-specific empirical data were used. The original objective remains NOT CLOSED.

## V8 cumulative release — 2026-11-27 KST

The authoritative `paper.tex` and `paper.pdf` retain the complete V1–V7 manuscript and append the V8 theorems. Reproduction (Python 3, NumPy and SciPy):

```sh
OPENBLAS_NUM_THREADS=1 python verify_v8.py > v8_report.txt
python verify_v8_contact.py >> v8_report.txt
OPENBLAS_NUM_THREADS=1 python verify_v8_bulk.py >> v8_report.txt
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

`verify_v8.py` reruns the V7 rational certificate and verifies the V8 complex contraction, Cauchy remainders and global finite-bias comparisons. `certificate_v8.json` holds exact rational endpoints. `contact_v8.csv` contains exact slab checks. `bulk_v8.csv` contains floating-point cross-checks only. The proof in the manuscript controls the thermodynamic switched response at fixed positive eta and finite beta; neither the dirty unregulated dc limit nor the weakly scattered coherent-contact derivation is proved. The full finite-bias optimum is only certified for the stated clean low-bias interval. See STATUS.md.

Final PDF: 38 A4 portrait pages.

## V9 — 29 November 2026

Run in this directory with Python, NumPy and SciPy installed:

```
OPENBLAS_NUM_THREADS=1 python verify_v9.py
python verify_v9_contact_dc.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
sha256sum -c SHA256SUMS  # on original archived bytes, before rerunning code
```

`verify_v9.py` executes the inherited V7 residual certificate, then the exact Bareiss/majorant certificate and opposite-gate full-bias voltage enclosure. `verify_v9_contact_dc.py` checks the rational contact and shifted-Gaussian inequalities. `deepnote_v9.txt` records two actual sequential live runs in an existing shared project; independent numerical corroboration succeeded, experimental workbook download was blocked. `certificate_v9.json` and `contact_dc_certificate_v9.json` contain exact rational outputs. All results are for explicitly delimited models; consult the cumulative status ledger.


## V10 — 30 November 2026 (KST)

Authoritative cumulative 47-page A4 English manuscript, retaining V1–V9 and adding three constructive mathematical results. Run from this directory:

```sh
sha256sum -c SHA256SUMS
python -m pip install -r requirements_v10.txt
# Optional full reconstruction of the inherited finite-bias certificates:
OPENBLAS_NUM_THREADS=1 python verify_v9.py
OPENBLAS_NUM_THREADS=1 python verify_v10_gate.py
OPENBLAS_NUM_THREADS=1 python verify_v10_contact_bath.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

`certificate_v10_gate.json` contains the rational 48-site sign-margin certificate and inherited opposite-corner voltage bounds. The V10 proof gives exact all-gate optimality at 1 mV. `certificate_v10_contact_bath.json` separates exact rational contact bounds and floating-point stationary bath checks. `v10_gate_report.txt`, `v10_contact_bath_report.txt`, and `ENVIRONMENT_V10.txt` record executed checks and environment. `github_actions_v10.yml` is an optional manual workflow template for the private research repository, not an executed workflow. No external solver was needed for the completed results; no paid compute used. Source data access failures and remaining interfaces are documented in STATUS.md. Overall original target NOT CLOSED.

## V11 — 1 December 2026
`paper.pdf` is the cumulative 52-page manuscript, with LaTeX source `paper.tex`. Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify_v11.py` from this directory (Python 3.13.5 and NumPy 2.3.5 used). Outputs: `v11_report.txt`, `certificate_v11.json`, `finite_dc_v11.csv`. The rational tests and small floating numerical checks are distinguished in the report. `material_access_v11.txt` logs failed alternate public data downloads. All prior proof scripts and certificates are retained; no prior version PDF is separately included. The original 81 V10 payloads were verified before editing; this does not mean all inherited proofs were rerun. `STATUS.md` states the exact CLOSED and OPEN interfaces. No external solver was used for V11; prior GitHub workflow is retained for V10. No experimental raw dataset acquired or measured.

## V12 (2026-12-02 KST)
Run `OPENBLAS_NUM_THREADS=1 python verify_v12.py` from this directory. It uses Python, NumPy and SciPy only; exact rational arithmetic is from the Python standard library. The JSON certificate and CSVs distinguish exact scalar inequalities, numerical illustrations, and transforms of published nominal measurements. See STATUS.md and material_access_v12.txt. Recompile paper.tex with pdflatex twice. No external specialist solver or new measurement was required for these scoped theorems. Original full nonlinear dc, quantum/curved-contact and material optimization targets remain open.

## V13 update (3 December 2026 KST)
The cumulative manuscript is `paper.pdf` with source `paper.tex`. V13 establishes a fixed-finite-correlation, bath-free strong-disorder DC cancellation theorem, a coherent planar phase-transfer estimate, an independent phase-dephasing error bound, and robust efficiency ceilings. It does not establish metallic weak-disorder DC or full curved-contact and actual-material optimization. See the final section of `STATUS.md` for scope.

Reproduce the new numerical diagnostics and rational checks with:
```
OPENBLAS_NUM_THREADS=1 python verify_v13.py
python plot_v13.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
sha256sum -c SHA256SUMS
```
The manifest checks the released bytes, so run the checksum command before generating new output or compare newly generated outputs separately. See `certificate_v13.json`, `v13_report.txt`, `dc_identity_v13.csv`, `localization_v13.csv`, and `phase_transfer_v13.csv`. Numerical data are not experimental measurements, and re-running the code is not a formal proof of the analytic theorems. The archive's earlier GitHub workflow remains a historical optional configuration, not an executed remote run. No external professional solver or new device fabrication design is required by the V13 results.

## V14 update (13 December 2026 KST)
The authoritative cumulative manuscript is now the 66-page A4 `paper.pdf`, with `paper.tex` as the complete source. V14 adds the centered-disorder joint-limit theorem, exact static Gaussian phase-network averaging, robust nonlinear load matching, and a globally optimized finite-bias passive-load circuit. The original fixed weak-disorder metallic DC, curved contact derivation and calibrated material optimization remain OPEN. See the V14 section of STATUS.md for the domain of each result.

```
sha256sum -c SHA256SUMS  # check released bytes BEFORE regenerating outputs
OPENBLAS_NUM_THREADS=1 python verify_v14.py
OPENBLAS_NUM_THREADS=1 python plot_v14.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```
The new code uses NumPy, SciPy, Matplotlib and Python's standard-library exact integer/Fraction arithmetic. `certificate_v14.json` records rational bounds and separate floating-point diagnostics. `loaded_device_v14.csv`, `static_phase_v14.csv`, `v14_report.txt`, `ENVIRONMENT_V14.txt` and `v13_payload_audit_v14.txt` document the run. The model blueprint is `blueprint_v14.md`, illustrated in `fig_blueprint_v14.png`; it is not a physical fabrication-ready design. No external specialist solver or new real measurement was performed. The prior archive contents are retained without nesting old ZIPs. The historical title and version instructions above describe earlier releases, not the current page count.

## V15 release (14 December 2026 KST)
Current main manuscript: `paper.pdf` (70 A4 pages), complete cumulative English paper. `paper.tex` includes the V15 proofs, with `v15_section.tex` also provided for review. The new joint gate/load exact output-power optimum is for the V14 ideal drive-only, clean 0 K device. The finite-band lead construction and arbitrary-order switched Gaussian remainder extend the theory; real material and fixed weak-disorder dc remain open.

Reproduce from this directory with Python 3, NumPy, SciPy and Matplotlib (recorded runtime versions in certificate_v15.json):
```
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python verify_v15.py
python verify_v15_moments.py
python draw_blueprint_v15.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```
The current manifest is for the distributed bytes before re-running (generated floating diagnostics and PDF metadata may change). Historical V14 manifest and its verification output are retained. V15 uses the manifested V10 higher-order tensor bounds and V14 fixed-gate load certificate rather than claiming to independently re-run every historical computation. New verification logs include the initial failed loose-tail attempt. See STATUS.md for precise scope and remaining interfaces. No specialist remote runner or new measurement was used.
