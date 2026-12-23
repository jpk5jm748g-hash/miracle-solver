# FLOQUET GTSM R16 — cumulative research article

Authority: `main.pdf` (106 A4 portrait pages), `main.tex` (single compilable source including supplement). Main article pages 1–99, R16 supplementary proofs pages 100–106. Standalone reading extracts are also distributed outside the slim archive. Use the full authority PDF for internal references across the boundary. R16 preserves R1–R15 and directly transfers the all-temperature auxiliary KMS commutator gap to the **original** R14 Davies bath. It proves uniform linewidth bounds, a secular-frequency-merging discontinuity, Gaussian finite-resolution local thermodynamic spectral convergence, and quantitative conditional isolated Gibbs equilibration. Read `STATUS.txt` for hypotheses and unresolved stronger assertions.

## Reproduce
From the extracted directory, install `requirements.txt` and execute:
```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/verify_r16.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/verify_r15.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
Numerical output is in `results/verification_r16.json`. Logs of fresh R16 and isolated R15 rechecks are in `audit_logs/`. Earlier code, results and historical status records are preserved; reexecution may modify result hashes. Numerical checks are deterministic floating-point tests, not a proof of uniform size scaling. The imported auxiliary-form theorem is Bergamaschi–Chen arXiv:2510.08533v2, Theorem V.1 and Lemmas III.4/A.2. The finite uniform constant from that theorem has not been evaluated numerically. All exact derived comparison steps are in Section 23.

The R15 ZIP hash and all 132 internal hashes were verified. Its separately mounted PDF had a different hash; the internally verified archive version was used as the basis. Main/Supplement PDF separation is a reading convenience; there is one authoritative cumulative source and PDF in this archive. No measured physical apparatus data, generic isolated-system ETH proof, arbitrary-bath exact spectral law, or unconditional 100% efficiency claim is included.
