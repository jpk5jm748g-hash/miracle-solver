# Nonequilibrium Exciton–Polariton Condensation and Coherence — V15

Author: Han Jae Jun, Chungnam National University  
Release: 2026-12-03 KST

Authority: `Nonequilibrium_Exciton_Polariton_4Tool.pdf`, a 118-page English A4 cumulative article. The main TeX retains all prior extensions and adds Section 29. Historical sources, figures, ledgers and results are retained; older compiled PDFs and auxiliary TeX files are omitted. There are 89 cumulative scoped results, not a complete solution of the unrestricted research goal. See `STATUS.md` for exact limitations.

## Reproduction
From the archive root:

```bash
sha256sum -c SHA256SUMS.txt
python verify_v15_dependencies.py
OPENBLAS_NUM_THREADS=1 python verify_v15.py
```

The first command checks the released bytes; recomputation can change file hashes. The dependency script reruns the inherited exact continuous-wave-number certificate only. The V15 script executes exact local algebra and finite-time synthetic numerical diagnostics, writes JSON and regenerates three vector figures. No certified stationary rate is claimed. Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, Numba 0.65.1 and Matplotlib were used locally. Prior tests remain in the archive; not all were rerun. No external solver or measured data were used.

Rebuild with TeX Live:

```bash
pdflatex -interaction=nonstopmode -halt-on-error Nonequilibrium_Exciton_Polariton_4Tool.tex
pdflatex -interaction=nonstopmode -halt-on-error Nonequilibrium_Exciton_Polariton_4Tool.tex
```

V15 extends the original-field nonlinear phase reduction to arbitrary fixed finite slow horizons and constructs a renormalized Gaussian-noise diagonal. It adds an exact signed continuum winding observable, a homogeneous attraction theorem, interacting quantum occupation bounds and an exact positive-density counterexample, and a thermodynamic phase-sector eigenvalue theorem. These scoped results do not solve the remaining general raw-OU persistence, exact unsigned intensity, sharp full basin, material-specific microscopic bath or unrestricted thermodynamic dynamic exponent problems.
