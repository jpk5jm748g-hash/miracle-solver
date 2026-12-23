# Floquet GTSM R19 cumulative authority

Han Jae Jun, Chungnam National University. 1 December 2026 (KST).

`main.pdf` and `main.tex` are the sole cumulative authority (133 A4 pages). Main 99 pages; R16–R19 supplements pp.100–133; R19 new proofs pp.125–133. Historical sources embedded in main; no previous master PDFs duplicated. Prior R18 manifest verified (162/162).

R19 solves the exact all-site Davies spectral-density thermodynamic limit for the uniform transverse Ising member of the existing R14 model, with original finite-temperature rate law and fixed per-site couplings. The spectral limit is singular: uniform density tends to zero while the odd Pauli spectral measure keeps unit mass and is not tight. The proof extends to every fixed local interval on the unfolded cycle; the zero-frequency contribution uses the earlier R16 imported gap theorem. It constructs nonthermal exact eigenstate sequences at every finite-temperature energy density of that same integrable model. General nonintegrable ETH and arbitrary longitudinal-field secular limits remain open in this research. Read STATUS.txt for exact scope.

## Reproduction

From the archive root (verify before rebuilding):

```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/verify_r19.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

R19's numerical evidence is in `results/verification_r19.json` and `audit_logs/r19_numeric.log`. The program independently evaluates finite spin matrices with floating-point Bohr grouping, plus paired occupation sums and integrals. Proofs are analytic; the script does not establish exact Bohr independence by numerical tolerance. The optional GitHub workflow runs on a standard free runner after private repository setup. It has NOT been executed remotely. No external specialized solver was necessary. Old numerical runs preserved, not newly asserted as rerun. No hardware results are claimed.
