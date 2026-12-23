# RTSC R34 corrected cumulative A4 archive (2026-11-06 KST)

This package restores research files omitted from the smaller CMP cumulative archive.

- R34_Original_Research_Files/: 413 original research files reproduced byte-for-byte from RTSC_GTSM_R34_SINGLE_PAPER_FINAL_SLIM_NO_ARCHIVES_20261013.zip.
  Retains every original `src/`, `results/`, `figures/`, `cad/`, `audit/`, `docs/` entry, plus top-level README/reproduce/audit descriptions.
- Current_A4/CMP_Submission_A4_SLIM.zip: CMP A4 submission package, which contains the 12-page main PDF, LaTeX and code subset.
- Current_A4/Preserved_R34_Technical_Record_187p_A4.pdf: full 187-page research record, all portrait A4.

Intentional omissions from the original 416-item ZIP: `paper.pdf` (replaced by the A4 187-page edition), `paper.log` (build log), `SHA256SUMS.txt` (stale checksum ledger). The new SHA256SUMS file covers all payload entries; the checksum ledger and JSON audit itself are exempt from self-hashing. No research source, figure, result, or audit entries are dropped.

Technical PDF body audit: 186/187 pages match exactly in extracted body text (running headers removed); page 1 retains the original text from the abstract onward but adds a scope paragraph and changes the title/author. The exact original LaTeX source is included.

Scientific truth of proofs, engineering performance and independent simulation results are not certified by this packaging test.
