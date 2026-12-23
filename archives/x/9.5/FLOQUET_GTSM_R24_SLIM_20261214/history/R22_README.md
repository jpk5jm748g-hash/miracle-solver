# Floquet GTSM R22 — 3 December 2026 (KST)

Cumulative authority: `main.tex` and `main.pdf` (157 A4 pages). Submission main pp. 1–99; supplement pp. 100–157; R22 new proofs pp. 150–157. The slim archive preserves one authority PDF, full cumulative source, figures, code, results, original-version history and audit logs. The two-page `device/blueprint.pdf` is the separate pre-calibration effective-circuit blueprint. R22 adds a finite-duration revival SWAP, routed six-qutrit full density simulations, finite-horizon operating-point selection, T3 control, energy/readout ledgers, and exact resolvent and worst-state moment certificates. See `STATUS.txt` for precise closure and open items. This is not a fabricated device or proof of universal strong ETH/spectral collapse.

## Reproduce R22
From extracted root, verify the manifest **before** regenerating outputs:

```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python src/verify_r22_device.py
python src/verify_r22_extension.py
python src/verify_r22_readout.py
python src/verify_r22_theory.py
python src/make_r22_release.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
(cd device && pdflatex -interaction=nonstopmode -halt-on-error blueprint.tex)
```

`device/design_r22_baseline.json` and the baseline results retain the rejected baseline. `device/design_r22.json`, `schedule_r22.csv`, `schedule_r22_T3.csv`, `floquet_r22.qasm`, `engineering_budget.json` and the blueprint specify the revised operating point and assumptions. `device/BLUEPRINT_R22.md` records the initial and analytical-revision designs; `device/R22_B_TEST_MATRIX.md` records extended test choices. New simulations used ordinary local Python/NumPy/SciPy only; no remote execution or measured data. Prior verification records preserved, not all freshly rerun. Floating-point numerical checks are not rigorous interval enclosures. Full circuit/EM extraction and calibration remain open. Regenerated PDF bytes and logs can differ.
