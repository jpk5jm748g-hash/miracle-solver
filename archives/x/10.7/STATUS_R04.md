# QRNG–GTSM R04 — verification ledger (2026-12-02 KST)

**PARTIALLY CLOSED.** The 16 payload SHA-256 checksums of R03 passed before modification. The R04 manuscript retains R01–R03 mathematical content, with R04 additions. Older PDFs/TEX duplicates are omitted from the slim package. Historical status and checksum files are preserved.

| Obligation | R04 disposition |
|---|---|
| R01–R03 Bell, conditional entropy, finite-size EAT and extractor arguments | Inherited, scoped CLOSED; not re-proved by an external formal solver |
| Exact fast GF(2^192) multiplication, polynomial products and remainder | CLOSED algebraically; compiled local tests PASS |
| File-backed batching equivalence and bounded working memory | CLOSED mathematically; finite end-to-end tests PASS |
| Full-scale extraction | OPEN: 20 billion raw bits and 6.263 billion output bits not processed; I/O and compute bottleneck, side channels, crash behavior, secure output publication and secret erasure remain |
| Event-ready two-link false-flag tolerance | CLOSED in stated honest preparation/loss model; actual optical-memory hardware not built |
| Unique rate/energy optima and full Pareto interval | CLOSED for dark-free specified model; global joint hardware optimization OPEN |
| Published historical raw-text mirror analysis | Executed PASS, 4746 rows -> 245, 196 wins; all aggregate counts match |
| Official 4TU archive identity | OPEN; official download failed; mirror blob ID recorded |
| Actual 100-billion-scale or 10-billion-trial hardware measurements | OPEN; no new physical random bits generated |

## R04 executed verification
- C++ (g++ 14.2, x86 PCLMULQDQ) exact field-product comparisons: 20,000; polynomial products 40; remainders 40; multipoint evaluations 13,568. 8,192-point tree 0.750973 s vs Horner 1.46838 s (same field multiplier). Timings are local measurements on deterministic fixtures.
- File-backed extraction: 4,099 raw bits -> 257 output bits, four batch sizes matched independent R03 Python reference. 1,572,864 raw bits -> 8,192 output bits, batch sizes 2,048 and 8,192 agree. See `verification_r04.json` and `verification_fast_r04.json`.
- Exact rational sine/cosine bounds: x_q approximately 0.333662649; x_E approximately 0.356944806 for e0=c0; x_r approximately 0.400383969. At alpha=0.1, h=0.99, eta=0.995, v=0.99, x=0.4, conditional false-flag probability d=10^-9, S_H > 2.76674205. These are chosen model parameters, not measurements.
- Illustrative dark-free model with nu0=1 GHz: true herald rate <=1693.6128/s; mean acquisition time >=68.3395 days for 10^10 true heralds; ideal net rate <=837.6559 bits/s neglecting extractor latency. No universal hardware bound claimed.
- Inherited conditional certificate m=6,263,154,593, net=4,945,970,369 bits; abort-weighted error <2^-37 in inherited causal/seed model. No new certificate gain in R04; accelerated backend preserves the map.
- Public mirror retrieved through GitHub connector; filtering executed in JS. Git blob SHA 6dc3c74459d9186012ecb461c12b805acc3e88c7. 4746 rows, 245 accepted, 196 wins, exact S=16036094/6619647; chronological accepted order; lag-one ACF=-23/490. The original archive MD5 reported by 4TU is 342f29f8288c46575818acd2acebd535, not verified against the mirror. The raw input file is not redistributed here. Python parser supplied for repeat with mirror bytes. See `verification_public_r04.json`. No claimed new private entropy or absence of device memory.
- No specialized external solver needed for exact arithmetic, local compiled tests and analytic one-variable optimization. GitHub public data was retrieved, but no GitHub Actions run, no commit, and no Deepnote use in R04. Historical R01 Deepnote records retained only as historical evidence.

## Remaining blockers and design decisions
R04 retains R03 seed/output sizes, uses a specified dual independent link model with ideal analyzer success fraction 1/2, chosen efficiencies and an illustrative 1 GHz scale. It does not establish those hardware parameters jointly feasible. The batch algorithm repeats the raw-file scan: 764,570 scans at B=8192, 1.911425 PB logical reads for the full input. Faster large polynomial backends and a secure deployment audit remain needed. The compiled tool is an x86 test/reference implementation, not constant-time; ARM/M4 port and full-scale benchmarks have not been run. Output writing is not hardened for aliasing, crashes or partial publication. No hardware-level 100% closure, physical efficiency, or experimental generation is claimed.

PDF: A4, 33 pages. Built with pdflatex; latest build has no overfull boxes or unresolved references. See README for reproduction.
