# Majorana four-geometry research — R19 cumulative package

Han Jae Jun · Chungnam National University · 26 November 2026 KST

This archive retains the R02–R18 manuscript, proof sections, code and data,
and adds the R19 global R13 branch certificate, exact finite-wire inertia,
transverse spectral extension, local hopping pulse, finite-band bath and
local-Andreev discriminator. The original R13 fixed-phase global branch
problem is certified; the actual nonlinear 3D/junction/bath handoffs are
not claimed complete. See STATUS.txt and r18_status_history.txt.

- `manuscript.pdf` (83 A4 pages) and `manuscript.tex`, with section sources
- `device_blueprint_A4.pdf` (19 A4 pages) and drawing sources
- `r19_section.tex`: R19 theorems, proofs, arithmetic budgets and scope
- `r19_branches.py`, `r19_global_certify.py`: original R13 global selection
- `r19_wire_certify.py`: uniform-field error, rational block inertia and
  patch / transverse / contact bounds
- `r19_bath_verify.py`: reservoir and constrained local-defect comparison
- `r19_*_results.json`: complete new numerical proposals and certificates
- `SHA256SUMS.txt`: SHA-256 of each delivered file (except the manifest)

Run the new checks in the indicated order:

```sh
python r19_branches.py
python r19_global_certify.py
python r19_wire_certify.py
python r19_bath_verify.py
```

Run `bash REPRODUCE.sh` to run all 19 scientific programs and rebuild the
paper and drawings. This may be computationally expensive. Use Python
with requirements.txt, PyMuPDF, LaTeX/latexmk and ordinary IEEE
round-to-nearest arithmetic (no unsafe fast-math). R19 executed its four
new programs successfully; the 15 inherited PASS logs are preserved but
were not all rerun during R19. The R18 manifest was checked before editing.

Verify the distributed archive contents **before** rerunning:

```sh
sha256sum -c SHA256SUMS.txt
```

Reproduction can change generated-file bytes or PDF timestamps; the
manifest describes the delivered files, not future regenerated files.
All dimensions and parameters are reference-model inputs, not a measured
or fabrication-certified device. No single zero-bias peak is an identifier.
