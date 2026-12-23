# QRNG–GTSM R09 SLIM CUMULATIVE

English cumulative manuscript and updated optical/electronic architecture blueprint. R09 is a distinct nominal 8-block, 400-million-round policy with loss-location coding; prior R08 32-block reference and all prior results are retained. See STATUS.md for evidence scope and unresolved requirements. The ZIP contains deterministic test generators, output hashes and original console logs, not gigabyte-scale reproducible public fixture bytes. All old code and results retained. Previous R08 standalone PDF/TEX and blueprint superseded by cumulative R09 versions; original R08 archive unchanged.

Reproduce on a compatible local Linux x86-64 CPU with PCLMUL/SSE4.1, Python 3.11+, g++ and Boost headers:

```
sha256sum -c SHA256SUMS
python design_r09.py
python test_r09.py --small
python test_r09.py --full best_grid
python test_scheduler_r09.py
python test_controller_r09.py
python verify_physics_r09.py
pdflatex QRNG_GTSM_R09.tex  # twice
pdflatex blueprint_r09.tex  # twice
```

The full-block benchmarks create public deterministic temporary data and are not cryptographic security tests or actual Bell events. Reference voter assumes immutable isolated files and a trusted clock; do not use this code as a deployed entropy source. No new external specialist solver run. Earlier workflow and Deepnote logs are historical, not new evidence. SHA256SUMS covers the delivered files except itself.
