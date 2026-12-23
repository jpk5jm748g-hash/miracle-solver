# Topological Casimir Torque — R16 cumulative research package
Version R16, 2026-11-25 KST. Han Jae Jun, Chungnam National University.

Authority: `topological_casimir_torque_r16_cumulative.pdf` (81 A4 pages) and `tex/topological_casimir_torque_r16_cumulative.tex`. All R1–R15 manuscript sections retained, with the new R16 section and updated abstract/conclusion. The previous R15 data/code are retained. Prior final PDFs and superseded TeX are omitted.

## Reproduction
Python 3, NumPy, standard IEEE-754 correctly rounded basic operations (no fast-math), and a LaTeX distribution with the existing packages. From this directory:

```sh
python src/r15_finite_cell_allorders.py
python src/r16_exterior_certificate.py
OPENBLAS_NUM_THREADS=1 python src/r16_dipole_blocks.py
(cd tex && pdflatex -interaction=nonstopmode -halt-on-error topological_casimir_torque_r16_cumulative.tex)
# run LaTeX again to resolve references
```
The complete inherited R15 numerical calculation can be replayed with `OPENBLAS_NUM_THREADS=1 python src/r15_continuum_enclosure.py` (not rerun in R16). See historical R15 README and STATUS for its separate scope.

## R16 scope
The translation angular cutoff is proven analytically and by exact rational bounds for all thermal modes, all rotations and the independent contrast rectangle up to 0.033. At J=84 its error relative to exact single-body responses is <1e-8 tau_ref. `results/r16_exterior_certificate.json` records these bounds and exact static probe blocks. `results/r16_dipole_blocks.json` records actual-volume directed intervals of the regular electric and magnetic j=1 responses, modes 1–10 and static electric dipoles. These enclose the exact full self response, but do not solve every internal mode individually. The conventional exterior normalization factors are specified by the paired incident and translation conventions; the stored matrices are explicit regular-field response bilinear forms. No completed J=84 high-accuracy solve or experiment is claimed. `checks/STATUS.md` separates the certified results from the remaining numerical interfaces.

`checks/SHA256SUMS.txt` covers all package members other than itself; paths relative to this directory.
