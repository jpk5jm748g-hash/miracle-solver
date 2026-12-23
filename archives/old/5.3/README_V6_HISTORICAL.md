# Quantum vortex dynamics V6 (cumulative)

Read STATUS.txt first. QUANTUM_VORTEX_V6.pdf and QUANTUM_VORTEX_V6.tex are the cumulative authority. Previous raw data, numerical certificates and historical statuses remain included. The verified V5 archive is the baseline; earlier main PDFs/TeX are omitted to avoid duplicate authority copies.

## Reproduce the V6 certificate

From this extracted directory:

```sh
sha256sum -c SHA256SUMS.txt
python overlap_v6.py
```

The script checks the frozen refined rational core and trial jets, positivity, polynomial residuals, all weighted Poincare/Schur bounds, exact resonance enclosure, eigenvector errors and the nonzero overlap. Compare the regenerated overlap_v6.json to the shipped result. No SciPy is required for this exact recheck. Optional `python gap_v6.py` repeats the coarse V4-input R=20 check. Optional `python refine_v6.py` regenerates floating-point candidates and tunes the frequency, with NumPy and SciPy; do not overwrite the frozen certificate without preserving a copy. Exact candidate regeneration may depend on solver/library versions. Historical rechecks: `python core_cert_v4.py`, `python mode_cert_v4.py`, `python verify_v5.py`. Earlier scripts and data retained; see historical README and DATA_ATTRIBUTION.txt. The new mathematical theorems are proved in the manuscript, not verified by a proof assistant.

## Compile

Run twice: `pdflatex -interaction=nonstopmode -halt-on-error QUANTUM_VORTEX_V6.tex`. The included PDF is the authority; exact PDF bytes can differ between TeX environments. No new DNS or helium many-body computation. SHA256SUMS.txt covers all included files except itself.
