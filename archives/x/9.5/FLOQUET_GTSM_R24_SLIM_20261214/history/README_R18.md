# Floquet GTSM R18 cumulative authority

Author: Han Jae Jun, Chungnam National University. 1 December 2026 (KST).

The single cumulative English authority is `main.pdf` (124 A4 pages), built from `main.tex`. It preserves the R1–R17 mathematical content and adds R18 Section 25: 99-page main article, 7-page R16 supplement, 8-page R17 supplement, and 10-page R18 supplement (pages 115–124). Only the latest authority PDF and source are in the slim archive; old master PDFs are not duplicated.

## R18 results

* Explicit exponential weak-ETH concentration and local trace-distance estimates, strengthening the central-shell scar bound without claiming universal strong ETH.
* A fixed-interaction, fixed-boundary-bath counterexample to universal exact secular thermodynamic convergence: distinct even/odd full-time correlation and spectral limits, not merely a discontinuity obtained by changing a Hamiltonian.
* A Gaussian completely positive averaging construction, improved joint radius/resolution comparison, weak limits of normalized unitary spectral measures, and exact edge-resolution crossover for both the initial rate and entire correlation spectrum.

Read `STATUS.txt` and the last proof ledger for exact assumptions and remaining research. Generic chaotic strong ETH, the original all-site finite-temperature bath's exact secular spectral limit, and measured hardware efficiency are not established. Universal claims contradicted by a counterexample are false, not positively solved.

## Reproduction

From the archive root:

```bash
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/verify_r18.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The archived final numeric output is `results/verification_r18.json`; a rerun writes fresh outputs into `src/`. Independent full spin-space and one-particle checks use ordinary local NumPy/SciPy, not a specialized external solver. GitHub Actions `.github/workflows/r18-reproduce.yml` is provided for optional reproduction in a private repo and was not remotely executed. Earlier numerical records are retained and hash-verified, not all rerun. No hardware experiment or interval-arithmetic certificate is claimed.

Use the combined authority for references across supplements. The separate PDF reading extracts and standalone verification script are supplied outside the archive. The R17 input manifest verification and historical records are in `audit_logs/` and `history/`.
