# UQS R01 — Slim cumulative research package

English manuscript: `UQS_R01.tex` and `UQS_R01.pdf` (A4 portrait). This is the first research version in this conversation; no previous manuscript was supplied. The author/affiliation are the requested manuscript identity, not independently verified. No contact email or peer-review status is asserted.

## Reproduce

Use Python 3 with the listed dependencies, then run:

```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
python simulate.py
python circuit.py
python exact_certificate.py
```

Check the manifest before rerunning if your Python or dependency versions differ: numerical output can differ by roundoff and environment metadata. The scripts overwrite only their named generated output files in this directory. For the LaTeX source, use `latexmk -pdf UQS_R01.tex` with a standard TeX Live installation.

- `simulate.py` and `results.json`: dense classical reference calculations; not interval arithmetic or quantum hardware runs.
- `circuit.py`, `twisted_ring.qasm`, `circuit_test.txt`: independent gate-level matrix check and OpenQASM 3 for the 16-step twisted Ising circuit. The separate exact optimizer selects 13 steps in a hypothetical noise model; the 16-step circuit is a regression test, not that optimizer's selected circuit.
- `exact_certificate.py`, `exact_certificate.json`: exact rational Pauli commutator arithmetic and finite-library gate minimization. Noise premise is illustrative, not calibrated.
- `deepnote_reference.py`, `DEEPNOTE_STATUS.json`: actual registered external block and provenance. Live execution was rejected for parallel-project quota. No successful Deepnote run, no hardware output, and no measured advantage.
- `STATUS.md`: local proof scope and open obligations.

The mathematical certificates are the proofs and exact inequalities in the manuscript. Floating-point observations are consistency tests only. No external dataset is required. The query-optimal qubitization/QSP synthesis theorem is cited; the package checks the walk and polynomial, not an independent phase synthesis implementation. All resource optimization is relative to specified constraints and a finite candidate library.
