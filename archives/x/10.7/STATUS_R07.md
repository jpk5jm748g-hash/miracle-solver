# QRNG GTSM R07 — 12 December 2026 (KST)

**PARTIALLY CLOSED.** All 39 prior R06 checksums passed. All earlier mathematical content and reference records retained in the cumulative manuscript and files. Prior standalone PDF/TeX and duplicate earlier blueprint are available in original R06 ZIP; current archive contains latest cumulative versions only. No universal physical efficiency optimum, hardware fabrication or experimental private entropy claimed.

| Obligation | R07 disposition |
|---|---|
| Exact revised finite-grid certificate | CLOSED within specified 6,063-pair grid, 100M rounds/block, 32 blocks; inherited honest model |
| Quantum security of delayed seed | CLOSED under inherited R05 causal and independence model; 2^-35 abort-weighted, <=900 extra pre-seed classical leak bits |
| Per-seed risk | CLOSED (elementary Markov bound, not per-seed certification) |
| Complete revised-size general-mode dense extraction | PASS; two exact implementations, all 6,224,709 bytes match, 72 direct parity coordinates; deterministic fixture only |
| Original 20-billion-bit arbitrary-input R06 hash | OPEN; R06 structured diagnostic retained, new R07 has 100-fold smaller input |
| Full revised-size setting generation | PASS; all 100,000,000 symbols, 100,000-symbol independent prefix, budget and faults |
| Compact authenticated controller | PASS on two-block fixture, nine checks; trusted HMAC keys/loggers, private staging; not information-theoretic log authentication |
| Discrete clock energy/rate optimum | CLOSED in fixed-q renewal and affine power model; all 1,667 endpoints compared exactly |
| Official Delft primary binary identity | OPEN; two public mirrors agree all 4,746 lines modulo CRLF/LF, official archive download failed |
| Revised optical and controller blueprint | PROVIDED; system-level design, not component/mask fabrication or measured joint performance |
| Entire 32-block authenticated session, fixed-release and production audit | OPEN; benchmark is individual block, no full session runtime, authentic timestamps, key/seed provisioning, side-channel isolation, fixed deadline, secure erasure or crash-recovery proof |
| Actual optical apparatus and private Bell data | OPEN |
| Universal physical rate/energy optimum | OPEN |

## Executed results
- R07: 3.2e9 trials, 32 blocks; gamma=93/2000, tangent 127/50, wins >=3,933,274/block, threshold CHSH 2.76692301075, entropy floor 49,798,695, output 49,797,671 bits per block. Net 217,462,017 bits after 32*36,751,983 settings seed bits and 199,999,999 common seed bits. Lower net efficiency than R06; R06 certificate unchanged. Improved honest CHSH is inherited model target, not measurement.
- Dense full revised-size fixture: R06 scalar CLMUL B=2^24, 49.1753 s; R07 VPCLMUL B=2^25, 109.578 s (concurrent runs). Full output byte equality, 72 coordinates and 156 small oracle checks. Intermediate same-size scalar 0.307966 s vs vector 0.748219 s; vector is slower, use scalar default. No worst-case timing guarantee. SHA-256 recorded in verification_dense_r07.json.
- C++ fixed-precision scheduler: 100M symbols generated, 36,418,926 bits used of 36,751,983, final-source rerun 26.6091 s, prefix 100,000 matches Python, budget exhaustion and no-clobber checks. Deterministic SHAKE fixtures have no private entropy.
- Controller: 19-byte log record, strict herald margin (600 ns + 20 ns < 621 ns); HMAC binds session/policy/index/type, read-and-verify same byte stream, session id consumed on abort, callback only after all-pass, no-clobber atomic publication. Nine fixture checks. The controller still publishes upon completion; an external fixed-deadline release gate is specified but unimplemented. HMAC tags and diagnostics must stay private. The seed callback is not a source of certified entropy. Record capacity at full 32 blocks is 60.8 GB plus other storage.
- Clock optimization: illustrative constant costs P0=0.01 W, attempt energy 10 nJ, admitted energy zero; fixed conservative q from R06. Rate optimum at 1.6666667 GHz, model rate 1,686.70315/s. Energy optimum at 993 MHz, model 0.00988441 J/admission, model rate 1,005.62368/s. Not measured; no independent physical universal bound. Horizon 23 days adequate in independent honest model; timeout exponent >3.44e6.
- Public mirror comparison used GitHub connector; two distinct blob SHAs, normalized full text equal. Official archive endpoint inaccessible; metadata 152,913 bytes, MD5 342f29f8288c46575818acd2acebd535. Earlier offline verifier retained. No new GitHub Actions run, commits, or Deepnote execution. No specialist solver required for the exact local calculations.
