# QPCP R62 — cumulative paper and self-contained verifier archive

24 November 2026 (KST). Author: Han Jae Jun, Chungnam National University.

Main result: In the standard R60--R61 physical unary-clock five-local Hamiltonian with M=2T+a positive projector terms, the R62 two-endpoint coercivity theorem gives the *full-space* NO lower H>=I/[16T(T+1)] without a factor a+1, for a QMA verifier rejecting every valid NO witness with probability >=1/2. A uniform strong-amplification choice q_yes<=1/(32T) gives normalized YES/NO thresholds 1/[32T(T+1)M] and 1/[16T(T+1)M]. The guaranteed gap is inverse polynomial, not constant. The R60 sine clock gives the matching T^{-2} unnormalized upper order.

FILES:
- QPCP_GTSM_R62_CUMULATIVE_20261124.pdf and .tex: A4 cumulative authority (R02--R62), retaining the unmodified historical R10 70-page PDF appendix.
- QPCP_R62_MAIN_20261124.pdf and .tex: self-contained English proof of R62 with standard FK definitions and bibliography.
- R62_ADDITION.tex: complete R62 addition included in cumulative authority, with in-manuscript local proof ledger.
- R62_MAIN_ADDITION.tex: identical mathematical statements/derivations with only the duplicative in-manuscript ledger table omitted for standalone layout.
- verify_r62.py and R62_FINITE_CHECKS.json: independent physical full-clock, exact rational 2x2 and random path checks.
- R62_PROOF_LEDGER.md: detailed claims, proofs, all-state handoffs and historical R60/R61 *finite implementation* correction.
- R62_INTERNAL_SHA256.txt: sha256 manifest for files inside ZIP (excluding itself).
- R62_REPRODUCTION_AUDIT.json: reproducibility report.
- Historic R46--R61 additions, checking scripts, verification data and ledgers preserved; obsolete interim rendered PNGs and stale draft archives omitted.

TO REPRODUCE from extracted ZIP:
1. `python3 verify_r62.py` (requires numpy and sympy).
2. `latexmk -pdf -interaction=nonstopmode -halt-on-error QPCP_R62_MAIN_20261124.tex`.
3. `latexmk -pdf -interaction=nonstopmode -halt-on-error QPCP_GTSM_R62_CUMULATIVE_20261124.tex` (requires a LaTeX distribution including pdfpages).
4. `sha256sum -c R62_INTERNAL_SHA256.txt` *before recompiling* if you want to verify exact packaged source bytes; newly compiled PDFs may differ in metadata while text/pages must match.

Fixed five-locality is interaction SUPPORT, not a nearest-neighbor embedding in T³ / solid torus / Möbius geometry. Uniform constant-relative-gap QMA-hard Quantum PCP remains NOT CLOSED.
