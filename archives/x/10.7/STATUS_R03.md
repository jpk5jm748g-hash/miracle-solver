# QRNG–GTSM R03 — verification ledger (2026-12-01 KST)

**PARTIALLY CLOSED.** CLOSED denotes a proved mathematical statement within its explicit assumptions, not a laboratory measurement. The R01–R02 manuscript is retained in the R03 cumulative authority PDF and TeX. Original R02 archive: all 12 listed payload hashes passed before editing. Original checksum list is preserved for historical audit; it describes R02, not current filenames.

| Obligation | R03 status |
|---|---|
| Bell/min-entropy/von Neumann entropy and EAT | CLOSED in inherited quantum causal model; R02 certificate retained |
| Explicit polynomial-hash quantum one-bit extractor | CLOSED, analytical collision/PGM proof; Rabin field tests passed |
| 52-group weak design and short-seed map | CLOSED, using cited quantum Trevisan composition theorem; exact ledger; not claimed minimal |
| Streaming settings sampler | CLOSED mathematically, fixed-state algorithm and finite-seed exhaustion/TV bound; reference test passed |
| Strict net expansion | CLOSED mathematically on acceptance, 4,945,970,369 bits; no real entropy produced |
| Bounded postmeasurement classical leakage | CLOSED for <=875-bit cardinality cost under unchanged causal model, not live device communication |
| Product/remainder evaluation tree | CLOSED exact algorithm and small reference cross-check; production fast backend OPEN |
| R02 ring rate optimum | CLOSED for its specified source model only |
| Unheralded low-gain source compatibility | CLOSED negative: S<2.0083, cannot attain R03 target; honest pass probability <exp(-28060) for ideal settings |
| Bell-excess proxy optimum and feasibility | CLOSED for stated independent-loss model; event-ready replacement needs real herald hardware |
| Causal timing conditions | CLOSED as sufficient inequalities with truthful uncertainty bounds; authentication and isolation OPEN |
| Public experimental benchmark | Published aggregate recalculation PASS; S=16036094/6619647, 196/245, ideal-setting local-null tail 0.03907767139. Raw chronological primary file not retrieved |
| Full-scale extraction and acquisition | OPEN: 100億 rounds not run; no production bit strings, fast finite-field performance, memory or leakage audit |
| Physical rate/energy and joint resource optimum | Scoped mathematical frontier CLOSED; measured jointly feasible caps, herald rate, visibility, power and timing OPEN |

## Exact and executed checks
- R03 n=10^10, gamma=27/2000, threshold 113234991 test wins, K=6263155617, m=6263154593.
- Settings seed L=1303552736; extractor seed D=13631488; strict net=m-L-D=4945970369. Savings versus R02=45552869 bits.
- Single-bit extractor error <2^-74, full extractor <2^-41, finite schedule TV <2^-149, abort-weighted soundness <2^-37 under the stated quantum causal/independent-seed assumptions. R02 honest completeness retained with the explicit schedule error addition.
- Python standard library: 2 exact field irreducibility checks, 662 small weak-design sets, 15 exhaustive nonzero polynomial input differences, all 65,536 non-dyadic scheduler seeds in a small instance (TV=13/1536), 100,000 streaming fixture rounds, 128-bit reference extraction with a 4096-bit deterministic fixture and linearity check, 40 exact multipoint checks, 3 causal guard tests. See verification_r03.json for raw result fields, environment, and timing. No statistical tests are used as a replacement for the security proof.
- Source data: Gill (2023), Table A1, doi:10.3390/appliedmath3020023; Hensen (2015), doi:10.1038/nature15759; primary dataset located at doi:10.4121/uuid:6e19e9b2-4a2d-40b5-8dd3-a660bf3c0a31. Dataset file endpoint inaccessible during session. No claim of chronological raw-data reanalysis. The old public data cannot generate new private entropy.
- New specialized external solver not required: all new computation is exact integer/rational arithmetic and reference testing. No Deepnote retry, GitHub commit or workflow execution. Historical R01 Deepnote results remain unchanged. R02 GitHub template retained, not an executed run. No research uploaded publicly.
- PDF compiled twice with pdflatex, 27 pages A4, rendered all pages and inspected three contact sheets; no overfull boxes or unresolved references. Existing hyperref PDF bookmark math-token warnings do not affect body equations.

## Decisions and remaining limitations
Retained R02 block and entropy witness; selected 192-bit fields/decoder, padded 512-bit graph seed, greedy group rule, cross-entropy cap gamma+1/50000, and kept 1024-bit entropy reserve. These are transparent design choices, not globally optimal parameter claims. Test fixtures are deterministic and not a source of private randomness. R03 identifies a real integration gap in R02: the low-gain switched source cannot meet the Bell expectation without genuine event-ready preparation or a redesigned high-pair-probability source. No after-the-fact coincidence postselection is allowed. Source/herald hardware, actual authenticated Bell records, downstream efficiency, phase/clock calibration, production-size extractor, side-channel and power measurements remain unverified. A universal resource-independent maximum in bits/s is not finite under unrestricted replication. No claim of 100% physical closure or experimentally generated random bits.
