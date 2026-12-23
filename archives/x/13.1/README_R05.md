# UQS R05 — cumulative research package (3 December 2026 KST)

Start with `UQS_R05.pdf` (A4, 50 pages), `STATUS.md` and `R05_REPLAY.log`. The manuscript retains the R01–R04 mathematical corpus and adds R05 Sections 33–39. Historical README/STATUS and data, certificates and solver records remain in this slim archive. Superseded PDFs and duplicate cumulative sources are omitted.

## Reproduce R05

```sh
sha256sum -c SHA256SUMS.txt
export OPENBLAS_NUM_THREADS=1
python r05_ring.py
python r05_walk.py
python r05_energy.py
python r05_continuum.py
python r05_route.py
pdflatex -interaction=nonstopmode -halt-on-error UQS_R05.tex
pdflatex -interaction=nonstopmode -halt-on-error UQS_R05.tex
pdflatex -interaction=nonstopmode -halt-on-error UQS_R05.tex
```

The optional `r05_ring_proposal*.py` scripts record the local floating least-squares proposal search. Exact acceptance does not depend on them. `r05_ring.py` proves the parity-network minimum by exhaustive BFS and independently accepts the improved 52-gate rational product using the inherited exact matrix enclosure. `r05_walk.py` implements exact Gray-index SELECT, verifies 24 primitive columns using integer cyclotomic arithmetic and 256 logical selector cases, produces parameterized and dyadic-angle OpenQASM, and checks their initialized isometries numerically. `r05_route.py` performs exact disjoint-wire inverse cancellation, compares five routing candidates and emits the 8779-gate grid circuit (requires the initial logical placement given in JSON and section 35 of the manuscript). `r05_energy.py` establishes ideal fixed-range 19–24 data-qubit bounds for the R04 quartic example; this is not a compiled 24-qubit field circuit. `r05_continuum.py` produces the 997-dimensional compressed matrix with integer coefficients scaled by 1e16, certifies all entries and simulates only the vacuum spectator block; the uniform channel bound is analytic and not obtained by extrapolating that floating propagation.

The dyadic rotation library is distinct from R04's fixed-rational alphabet or Clifford+T. The 52-gate ring and GQSP use different evolution times. The grid is a generic logical device blueprint, not an actual fabricated or calibrated device. All R05 computations are local exact integer/rational arithmetic, finite graph search or standard numerical linear algebra. No new GitHub or Deepnote execution was needed. The historical GitHub R02 test is not independent verification of R05.
