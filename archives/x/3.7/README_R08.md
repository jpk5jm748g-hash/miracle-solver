# NAT R08 — cumulative research package

English manuscript: `NAT_R08.pdf`, `NAT_R08.tex` (62 pages, R01–R08). R08 source contains the cumulative main text; `r08_sections.tex` is the inserted section for audit only, not a separate input required to compile. Historical numerical results, verification code and source figures preserved. `STATUS.md` specifies remaining limitations. Author/affiliation as in prior manuscript.

## Reproduction
From this directory, with the dependencies in `requirements.txt` (R08 actual versions recorded in `results_r08.json`):

```
OPENBLAS_NUM_THREADS=1 python verify_r08.py
OPENBLAS_NUM_THREADS=1 python filter_network_r08.py
python blueprint_r08.py
pdflatex -interaction=nonstopmode -halt-on-error NAT_R08.tex
pdflatex -interaction=nonstopmode -halt-on-error NAT_R08.tex
```

The R07 and earlier scripts and input/results are preserved. R08 does not claim to have rerun every historical computation. Use prior README/status files for their reproduction commands. For the R08 generic external solver, `github_rlc/generic-rlc-recovery.yml` is the actual workflow; `github_rlc/original_artifact.zip` is the original downloaded archive with its hash in `run_metadata.json`; unpacked original files and solver stdout are included. Full runner-level log has separately verified repository preservation; raw file download was blocked, as recorded. The `.cir` files outside `github_rlc/` are unexecuted alternative netlists, while the per-port numerical eigenproblem was run locally. No secret tokens or unpublished material uploaded to public repo.

## Design drawings and fabrication scope
`device_blueprint_r08.pdf`/SVG, `cpw_coupon_r08.gds`, `layout_coordinates_r08.csv`, `BOM_r08.csv` and `simulation_summary_r08.pdf`. The GDS is a **test coupon only**, not a production device mask. The BOM targets a harmonic per-port filter surrogate, not measured fabrication parameters. This is not a wall-plug efficiency certificate.

`SHA256SUMS.txt` covers every packaged file except itself. Use `sha256sum -c SHA256SUMS.txt` after extraction. Historical manifests are provenance records of earlier releases and do not describe the new file set. All original research results and raw logs from the prior ZIP are retained, except superseded full manuscript source/PDF (retained separately in the original ZIP). No historical ZIP is nested; the small new original GitHub solver artifact is deliberately included for byte-level provenance.
