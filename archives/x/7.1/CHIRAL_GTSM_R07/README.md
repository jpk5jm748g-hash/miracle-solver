# CHIRAL–GTSM R05 — latest cumulative authority (2026-12-03 KST)

Historical R04 retained R01–R03 proofs and added Fermi, interacting secular, exact relaxed resource optimization, molecular benchmarks and conceptual device diagram. R05 now supersedes it and preserves those proofs. Only the latest compiled manuscript is retained. R03 SHA-256 verified 34/34 in the extracted original archive; historical manifests apply to their own archives, not modified R04 files.

## Reproduction
```sh
sha256sum -c SHA256SUMS
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r02.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r03.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/certify_peak.py
python code/blueprint_r04.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r04.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/anchored_transport_r04.py
pdflatex -interaction=nonstopmode -halt-on-error CHIRAL_GTSM_R05.tex
pdflatex -interaction=nonstopmode -halt-on-error CHIRAL_GTSM_R05.tex
```
Run checksum verification **before** regenerating outputs. Ordinary local runs are floating-point consistency tests except the separately documented R03 exact rational certificate. The source and numerical outputs, figures, and ledgers are included.

## External solver
R04 GitHub PR [184](https://github.com/jpk5jm748g-hash/miracle-solver/pull/184), successful [run 47007558977](https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/47007558977), previous two failures recorded. `external/chfclbr_r04_public.yml` reproduces the successful workflow; `external/r04_github_results.json` retains numeric outputs transcribed from the actual job log and `external/r04_github_receipts.json` holds commits and errors. Original full job logs were inspected but not copied in full; linked logs may expire. Public data only. No Deepnote. R04 TDHF failures not relabeled as successful: the successful optical calculation is nonrelativistic TDA. Scalar X2C-reference DF-MP2 basis comparison is not complete-basis certification. R03 isolated SOC and R04 orbital energies used in a **contact-synthetic** surrogate, not a real contact prediction. All assumptions and remaining issues are in `verification/STATUS.md`.

## Source of molecule
NIST CCCBDB, experimental geometry listing for CHFClBr CAS 593-98-6, Bauder et al. (1997), https://cccbdb.nist.gov/expgeom2x.asp?casno=593986&charge=0 . Prior R03 and R04 benchmark logs are distinct; no physical junction data were supplied. The 4-tool conceptual device blueprint is in `figures/device_blueprint_r04.pdf`. Overall universal CISS and actual 100% device efficiency are NOT CLOSED.

## R05 extension — current authority
The current authority is `CHIRAL_GTSM_R05.pdf` / `.tex`; all R01–R04 proofs and data are retained. The R04 instructions above remain historical except that the main compile name is now R05. The inherited 54/54 manifest check is in `verification/r05_inherited_integrity.log`. New local reproduction:
```sh
python code/blueprint_r05.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r05.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/bandwidth_r05.py
python code/contact_r05.py
pdflatex -interaction=nonstopmode -halt-on-error CHIRAL_GTSM_R05.tex
pdflatex -interaction=nonstopmode -halt-on-error CHIRAL_GTSM_R05.tex
```
Exact rational certificates derive from sparse integer residuals and the proved coercivity constant; NPZ stores rounded density candidates. All model currents use synthetic units. The actual public professional solver benchmark is at https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/47051047422 ; original workflow at https://github.com/jpk5jm748g-hash/miracle-solver/blob/81cec5471c445399d40f0452aefd4a72b6cb9c4f/.github/workflows/chfclbr-public-response.yml . The standalone source `external/pyscf_response_r05.py` reproduces the calculation with Python 3.11, PySCF 2.8.0, numpy 1.26.4, scipy 1.13.1, h5py 3.11.0 (not run locally). Receipts and full complex derivative matrices are in `external/`. Selected numeric outputs transcribed from actual logs; full raw logs not included. No Deepnote, no professional solver disguised as local calculation. See `verification/STATUS.md` for precise limitations. The finite driven model and relaxed bounds do not establish a universal material CISS mechanism or unit thermodynamic device efficiency.

## R06 (12 December 2026 KST): current authority
- Main: `CHIRAL_GTSM_R06.tex` and `CHIRAL_GTSM_R06.pdf`. Earlier main TeX is preserved in `verification/R05_main.tex`; compile the R06 authority from this package root with `pdflatex CHIRAL_GTSM_R06.tex` twice. Historical filenames within older provenance notes refer to the earlier archive versions.
- Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r06.py` and `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/interacting_r06.py`. They regenerate R06 figures and JSON outputs. All analytic proofs are in `verification/r06_extension.tex` and the integrated PDF. The newly selected parameters are synthetic model units, not calibrated materials.
- R06 uses the exact matched finite-band three-orbital router; its Wilson loop, Gaussian perturbation and periodic-array extension; Fermi moment bounds; an explicit ideal spin chemical load optimum; and the additive finite-time CAR/oscillator cutoff certificates. No new external solver run; R03–R05 public GitHub calculations and existing selected logs are preserved. Earlier full remote logs remain outside the archive.
- `verification/STATUS.md` is the current closure ledger. `verification/R05_STATUS.md` and `verification/R05_SHA256SUMS` are historical. Verify current archive with `sha256sum -c SHA256SUMS` in the root.

## R07 (13 December 2026 KST): current authority
- Main: `CHIRAL_GTSM_R07.tex` and `CHIRAL_GTSM_R07.pdf`. The prior R06 source is preserved at `verification/R06_main.tex`; the prior R06 compiled PDF is superseded by the full new cumulative PDF, not duplicated. Earlier provenance notes refer to their historical archives. `verification/R06_STATUS.md`, `R06_SHA256SUMS`, and `R06_README.md` preserve the previous status, manifest and readme. Original R06 checksum check: 93/93 PASS (`verification/r07_inherited_integrity.log`).
- Run the commands below from the extracted package root. `verify_r07.py` generates the R07 Hamiltonian-level blueprint before its numerical checks, two spectra figures/outputs and the full local test data; `certify_r07.py` independently encloses the analytic bounds by exact rational arithmetic. Compile twice for cross-references. The numerical runs are not interval quadrature, and the analytic NESS construction is not a simulation of finite reservoirs.
```sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r07.py
python code/certify_r07.py
pdflatex -interaction=nonstopmode -halt-on-error CHIRAL_GTSM_R07.tex
pdflatex -interaction=nonstopmode -halt-on-error CHIRAL_GTSM_R07.tex
```
- R07 proves all-sector spin positivity, stationary current with infinite finite-band fermion reservoirs and untruncated oscillator, pointwise local convergence for the bounded negative shift family, exact resource bounds with thermal populations, a global fixed-device load efficiency enclosure, finite-band dissipation bound, contact error propagation and a correlated optical cross-spectrum perturbation theorem. The conserved-sector model is not general inelastic electron–phonon transport. No new external professional solver invocation; no Deepnote. Prior actual GitHub/PySCF records and omissions remain retained. No remote upload, new run ID, new artifact, or changed retention setting is claimed.
- Theoretical parameters and contact/optical random-matrix tests are synthetic. No actual molecular junction, normal-mode exchange, full correlated relativistic CD, fabrication-ready dimensions or wall-plug efficiency certification is implied. See the current `verification/STATUS.md` for exact closure boundaries.
