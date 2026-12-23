# QRNG–GTSM R05 — verification ledger (2026-12-02 KST)

**PARTIALLY CLOSED.** All 23 R04 payload SHA-256 checks passed before modification. R05 preserves R01–R04 mathematical text and verification code; earlier compiled PDFs and duplicate TeX sources are excluded from the slim archive. Earlier status and checksum manifests are retained. Inherited theorems have not been re-proved by a formal proof assistant.

| Obligation | R05 disposition |
|---|---|
| Modified Toeplitz two-universality | CLOSED algebraically; exhaustive small collision tests PASS |
| Delayed common seed with memoryful blocks, global all-pass event | CLOSED in specified DI model: substate smoothing, independent seed, reverse hybrid; no product-state assumption between blocks |
| Eight-block strict expansion | CLOSED as a design ledger on global pass, not a generated bit count |
| Preseed public metadata leakage | CLOSED as an alphabet-size bound; actual physical leakage OPEN |
| Exact packed chunk convolution | CLOSED algebraically; local C++/GMP reference tests PASS |
| Full-scale multi-block production hash, end-to-end controller | OPEN; no 20-billion-bit input hash or 80-billion-trial measurement run |
| Per-file atomic no-clobber publication | Tested PASS; all-session atomic commit, crash recovery, secure erasure, constant-time implementation and deployment audit OPEN |
| Official 4TU archive provenance | OPEN: metadata reverified; network/DNS and web endpoint blocked binary retrieval |
| Physical acquisition capacity, energy | Model-specific bounds CLOSED; real power, joint hardware feasibility, side-channel isolation and experiment OPEN |

## Executed R05 verification
- Exact seed ledger: 8 blocks, 80 billion trials, 50,105,236,744 gross bits, 10,428,421,888 setting-seed bits, 19,999,999,999 common hash-seed bits, 19,676,814,857 net bits. Eight-block abort-weighted error <2^-35, including <=900 bits of total additional preseed public metadata. No claims of per-accepted-state zero error. Five blocks are the minimum for positive net in this construction. R03 is superior in net bits/trial at eight blocks. 1,468 blocks would be needed for a higher per-block net ledger than R03, with separately recomputed error.
- Exact small two-universality enumeration: 1,263 nonzero difference/dimension cases, all collision counts correct. C++ small cases: 40 matched independent direct oracle. Large deterministic fixture: 8,388,608 input bits -> 2,500,003 output bits, B=2^20 and B=2^19 identical entire output, 34 coordinates independently checked. GMP 6.3.0; wall times 3.64654 s and 4.92870 s. Peak RSS 98,828 KiB / 101,132 KiB. Local Linux x86_64, not Apple Silicon or a full-size benchmark. Every 42 execution case also tested existing-output no-clobber and mode 0600. Invalid padding and invalid official archive fixture rejected. No fixture outputs treated as entropy.
- Full-size analytic counts at B=2^22: 4,897,619 integer product pairs, 5,134,835,463,944 summed packed chunk input bytes if reread; resident code reads raw+seed once (5 GB per block), uses 5,782,894,325 packed-array bytes plus workspaces. The 372.25 ratio relative to R04's 8,192-point raw-scan volume compares different logical access metrics, not measured speed or disk I/O. Full-scale RAM and computation time are not verified.
- New physical capacity example inherits R04's dark-free two-link rate cap 1693.6128 true heralds/s. At 8 blocks, mean acquisition >=546.7164 days per channel, net/mean-time <=416.5614 bit/s before extraction/aborts. 2,401 equivalent isolated channels necessary for 1 Mbit/s under this model (not a jointly feasible device design). Actual power not supplied.
- Primary deposit metadata: DOI 10.4121/uuid:6e19e9b2-4a2d-40b5-8dd3-a660bf3c0a31; data.zip 152,913 bytes, MD5 342f29f8288c46575818acd2acebd535. Direct `curl` failed: could not resolve data.4tu.nl; web endpoint unavailable. The new offline verifier has not been run on the genuine archive. R04's mirror blob and earlier chronological reanalysis retained unchanged.
- No new external specialized solver was necessary for the exact arithmetic and analytic proofs. Local GMP is a general integer arithmetic library. No GitHub Actions execution, no commit and no Deepnote use in R05. Historical R01 Deepnote evidence remains historical only.

## Decisions and remaining blockers
Eight blocks and the 900-bit metadata allowance are selected design parameters, not empirical values or optimal choices. The common seed MUST be independent of all acquired raw data, public transcript and adversary, drawn only after all blocks are fixed; it must never be reused to acquire additional blocks if independence fails. All blocks run despite individual failed tests, and only the global pass flag is released; detailed herald/timing/processing metadata must be hidden or bounded. The per-file hash tool is not a trusted Bell controller. The full session must be staged privately until global approval; secure whole-session publication and a fixed-time or isolated execution environment are still needed. The R03 Trevisan alternative remains available. No 100% physical efficiency or completed hardware experiment is asserted.

PDF: A4, 37 pages, cumulative R01–R05. Two pdflatex passes, no overfull boxes or unresolved references; inherited math-in-bookmark hyperref warnings only. R05 page layouts and final reference pages visually checked.
