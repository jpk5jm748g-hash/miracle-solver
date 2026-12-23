# UQS R04 — cumulative research package (2 December 2026 KST)

Read `UQS_R04.pdf` and `STATUS.md`. R01–R03 mathematical body is retained in the cumulative LaTeX source; prior status/README snapshots, reference data, codes and historical external solver records are preserved. Earlier PDFs and duplicate cumulative sources are omitted from the slim archive.

## Reproduce new certificates
Use the Python/NumPy/SciPy/SymPy versions recorded in `R04_REPLAY.log` (requirements are in `requirements.txt`).

```sh
sha256sum -c SHA256SUMS.txt
export OPENBLAS_NUM_THREADS=1
python r04_nonuniform.py
python r04_field.py
python r04_full_walk.py
python r04_replay_fixed.py
# Optional: regenerate the fixed-alphabet word proposals and exact certificates.
python r04_sk.py
python r04_replay_fixed.py
pdflatex -interaction=nonstopmode -halt-on-error UQS_R04.tex
pdflatex -interaction=nonstopmode -halt-on-error UQS_R04.tex
pdflatex -interaction=nonstopmode -halt-on-error UQS_R04.tex
```

- `twisted_ring_r04.qasm`: signed nonuniform 52-gate product at t=1.
- `twisted_ring_r04_positive.qasm`: positive 84-gate product at t=1.
- `gqsp_full_walk_r04.qasm`: complete 11-qubit parameterized circuit at t=5/46. Every instruction is a one- or two-qubit gate. The printed dense comparison is floating-point consistency evidence only.
- `r04_sk_words.json`: 31 exact fixed-alphabet word specifications. `r04_replay_fixed.py` independently verifies word enclosures, multiplicities, total gate count and total error. Its `fixed_gate_stream()` iterator generates the 1,351,154 gate instructions without a giant duplicate text file. The exact rational gates are specified by their matrices/quaternions in the manuscript, not calibrated device pulses.
- `r04_field.json`: exact arithmetic evaluation of a conservative uniform finite-spatial-graph interacting quartic field cutoff, not dense execution of its huge matrix.
- `R04_REPLAY.log`: actual local replay log. Historical `R03_REPLAY.log`, `GITHUB_STATUS.json`, and `DEEPNOTE_STATUS.json` are retained; no new remote run is claimed.

The 52-gate and GQSP circuits have distinct evolution times. The signed product requires reverse rotation angles and has larger absolute pulse duration. The unrestricted interacting spatial continuum QFT and universal hardware optimum remain open. No device data or thermodynamic efficiency measurements are present.
