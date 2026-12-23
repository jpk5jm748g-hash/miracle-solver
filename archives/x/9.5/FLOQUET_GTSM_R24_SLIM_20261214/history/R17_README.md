# Floquet GTSM R17 cumulative authority

**Author**: Han Jae Jun, Chungnam National University. 29 November 2026 (KST).

This is the **latest cumulative R1-R17** research article. The authoritative `main.tex` compiles to `main.pdf` (A4 portrait, 114 pages): main article **99 pages** plus R16 proof supplement **7 pages** and R17 proof supplement **8 pages**. The 99-page main remains under the 100-page manuscript cap; full source and one combined authority PDF are preserved. The new theorem supplement begins on page 107.

## New R17 results

- Direct local noncommuting, translation-invariant strong-ETH counterexample with microcanonical quantitative certificate.
- Uniform weak ETH for momentum-resolved eigenstates and a finite-temperature weighted variant under explicit clustering.
- Exact strict Davies frequency-merger discontinuity, and a distinct completely positive Gaussian spectral-resolution surrogate with explicit local thermodynamic-limit error.
- A \(T^3\) three-phase Fourier sideband theorem and \(Z_2\) selection rule.

The generic isolated strong-ETH claim and arbitrary exact infinite-volume strictly secular Davies generator are **not** universally closed; read `STATUS.txt` and the last section of the PDF. Recent related Gaussian-filter techniques and classical ETH constructions are properly credited in the references.

## Verify the archive

From the extracted archive root:

```bash
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/verify_r17.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

Use the generated `src/verification_r17.json` for a fresh run; the originally checked result is at `results/verification_r17.json`. A GitHub Actions workflow **ready to run after uploading to your own GitHub repo** is at `.github/workflows/r17-reproduce.yml`. It was **not executed** in this session. No external compute, quantum device, experimental calibration or certified interval arithmetic was used. Earlier R1-R16 numerical logs are inherited and hash-checked rather than all rerun here.

The separate Main/Supplement PDFs are distributed beside the ZIP for reading; **use the combined authority PDF** for internal cross-references. This archive is slim: it contains only the latest cumulative authority PDF/TeX plus source code, figures, results, historical proof logs, original status records and SHA-256 manifest, not duplicated older master PDFs.
