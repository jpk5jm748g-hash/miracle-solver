# RTSC R34 | Proof audit | 15 December 2026 KST

Read RTSC_R34_Proof_Audit_20261215.pdf first. Pages A1–A8 are the new mathematical note. Printed pages 1–187 reproduce the preserved technical record in order. Bookmarks point to the relevant proofs. This is a research audit of one project. The previously prepared 12-page CMP manuscript is retained separately as an archival item. Its wording has not been changed.

## Contents and provenance

- Original_R34 contains the unchanged research sources, data, figures, audits, device drawings, historical metadata and preserved PDF from CMP_RTSC_R34_RESTORED_FULL_CUMULATIVE_A4_SLIM_20261106.zip. The archive SHA-256 was aae08b562aec314712cad94f6f2d890615d20f0a220fcb95c4602ae7a4871ffc.
- All 416 entries in the prior checksum manifest matched before unpacking the nested CMP delivery and its two source archives. Each nested ZIP is now a folder. The prior checksum manifest and reproduction notes refer to the historical paths. Proof_Audit/source_index.json records the original nested paths, hashes and current paths of all 459 regular payloads. The cumulative manifest in the root applies to the new layout.
- Proof_Audit contains the new analysis in English, two reproducibility scripts, their logs, a packaging script and the source index. The numerical checks were run locally with Python, NumPy and SciPy. No external solver or device measurements were used. These checks cover the named calculations only. They do not certify every historical derivation.
- The exact rational checks use integer square roots and rational arithmetic. The analytic proofs are human-readable derivations. The 56.7 meV lower bound pertains to the uniform, pairing-only BCS class of R21. The R26 all-phonon curvature bound pertains to the specified two-electron cluster. The outstanding bulk and pressure questions are on A8.

## Reproduction

Run from this directory with Python 3.12.16. The numerical reproduction used NumPy 2.3.5 and SciPy 1.17.0, with one BLAS thread. The two numerical runs in the logs may differ in timing and in the last digits of iterative eigenvalues. The original datasets remain unchanged.

```sh
sha256sum -c SHA256SUMS.txt
python Proof_Audit/certify.py
python Proof_Audit/revisit.py
```

To rebuild the PDF, work on a copy. A standard TeX Live installation with the packages listed in Proofs.tex and PyMuPDF 1.26.6 is sufficient. PDF build timestamps may change checksums.

```sh
(cd Proof_Audit && pdflatex -interaction=nonstopmode -halt-on-error Proofs.tex)
python Proof_Audit/assemble.py
```

The versioned submissions, target descriptions, publication drafts, hardware protocols and other original files are retained as supplied. No submission was made.
