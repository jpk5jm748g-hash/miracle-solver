# Collective quantum radiation R09 — slim cumulative archive

Main: `Collective_R09.pdf` and `Collective_R09.tex`. This release preserves the R01–R08 proof content, numerical data, certificates, figures, code, logs and historical status records. The previous cumulative PDF is superseded, not embedded again; the previous source can be recovered from the new source using the reverse patch (R08_to_R09.patch). The original R08 archive was verified against 96 manifest entries before modification. No nested archives.

## Reproduction

```sh
sha256sum -c SHA256SUMS.txt
python r09_certificate.py
python r09_ring_delay.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python r09_verify.py
python r09_blueprint.py
pdflatex -interaction=nonstopmode -halt-on-error Collective_R09.tex
pdflatex -interaction=nonstopmode -halt-on-error Collective_R09.tex
```

Reverse source edit, if needed: `patch -R -o Collective_R08.tex Collective_R09.tex R08_to_R09.patch`, then compare with the source SHA-256 in r09_provenance.json. Prior manifests apply to their respective releases, not the current filenames. Rebuilding PDF bytes can change metadata; new computations are reproducible from their declared inputs. New scripts use Python Fraction, NumPy, SciPy and Matplotlib. No external solver was run in R09.

## Scope
R09 is a distinct reciprocal scalar network with 32 symmetry-preserving cells, a Lambda spin memory, explicit loss pseudomode and optical delay, not a numerical Maxwell solution of an actual Er:Si ring. The 99% probability certificates do not establish material feasibility or physical optimality. See STATUS.md. All design numbers are targets; prior R08 metal-torus results remain separate. No experimental dataset or measured new-device result is included.
