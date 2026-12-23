# QRNG–GTSM R08 | Cumulative research package
13 December 2026 (KST). English manuscript and system-level engineering blueprint. See STATUS.md for scope, limitations, prior security correction, and actual evidence. This is not a production-certified RNG or a claim that private quantum random bits have been produced.

## Main files
- QRNG_GTSM_R08.pdf/.tex — cumulative R01–R08 paper (latest edition).
- blueprint_r08.pdf/.tex — cumulative engineering blueprint (system/timing/controller requirements).
- design_r08.py, optimize_r08.py — exact arithmetic for score-preserving compression, seed ledger, nominal/robust operating point and noise margins.
- verify_theory_r08.py — finite exact illustrations; analytical quantum proofs in manuscript.
- controller_r08.py, test_controller_r08.py — logical fixed-release controller and 32-block scaled integration test.
- test_full_r08.py — actual 32-block full nominal dimension deterministic dense extraction stage, reproduces every input and output byte. Public SHAKE fixtures are NOT secret entropy. Reproduction can require several minutes on four local CPU workers; no guaranteed processing deadline. Large deterministic fixture bytes are regenerated, not stored. All hashes, per-block timing, full console logs, compiler/platform and code are retained.
- All earlier verification source, numerical JSON results, external-run records, public mirror provenance, historical status/checksum files and original mathematical text retained. Previous standalone PDFs and TeX replaced by latest cumulative versions to avoid duplication. Prior R07 archive remains available separately.

## Reproduce R08 (Linux x86-64 with PCLMUL, g++ C++17, Python 3.11+)
```
sha256sum -c SHA256SUMS
python design_r08.py
python optimize_r08.py
python verify_theory_r08.py
python test_controller_r08.py
python test_full_r08.py --workers 4 --count 32
```
Run reproduction in a copy: regenerated timing logs may differ from the preserved original checksums. The full run requires compiler, CPU carryless multiplication support, and temporary storage. `--small` selects an additional scaled fixture, not the full run. Main paper and blueprint can be compiled with pdfLaTeX twice using the included sources. HMAC is a computational trusted-log integrity check, not an information-theoretic proof of clock correctness. No external specialist solver was needed or run in R08.
