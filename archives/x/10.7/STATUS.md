# QRNG GTSM R09 — 14 December 2026 (KST)

**PARTIALLY CLOSED.** R08 input archive: 71/71 SHA-256 checks passed; unchanged prior archive remains available. This revision is cumulative, preserving previous mathematical text, code, results, and external execution logs. Prior standalone paper/blueprint binaries and TeX superseded in the slim package, not erased from older ZIPs. No laboratory private randomness generated or universal physical optimum claimed.

| Obligation | Disposition |
|---|---|
| Loss-position Rice code and conditional smooth entropy preservation | CLOSED in inherited quantum/causal model; exact inverse on accepted support, caps preseed |
| Joint finite block-length/setting/witness grid | CLOSED for chosen grid only: 30,315 nominal pairs, 6,063 robust pairs; each minimizes over 17 Rice parameters |
| R09 optimum single dense block | PASS: 409,087,061 input bits, 246,493,879 output bits; two partitions same full bytes; 22 independent direct parity coordinates |
| R09 full-block 400 million setting decoder | PASS on one deterministic fixture, separate from hash fixture; old decoder agreement on 100,000 symbols |
| Complete R09 eight-block extraction/acquisition/scheduler at optimal dimensions | OPEN; single full-size extraction and scheduler tested, scaled eight-block integration tested |
| R08 full 32-block extraction stage | PASS inherited; deterministic fixtures only |
| Arbitrary-input original R06 and compressed R09 ten-billion-round blocks | OPEN; large ledger arithmetic only |
| Fault-aware output corruption/abort bound and triple-lane voter | CLOSED as theorem under explicitly stated coupling and fault domains; scaled reference PASS |
| Independent full-session lane pair-fault and common-mode probability bound | OPEN; no measured or independently proved physical probabilities |
| Same-arm multipair contamination bound | CLOSED in stated geometric pair-number model; necessary, not sufficient; actual source/analyzer characterization OPEN |
| Fixed-horizon resource bound and storage ledger | CLOSED in selected model; energy accounting includes additional triple-lane costs but no measured energy |
| Updated system blueprint | PROVIDED; not fabricated chip, device layout or certified component integration |
| Independent physical seeds, authenticated complete Bell acquisition, causal isolation, fixed-time release, side channels, crash safety, secure erasure | OPEN |
| Official Delft primary binary identity | OPEN; DOI metadata located again, primary binary unavailable via web; previous mirror records preserved |
| Universal speed/energy optimum and actual private experimental data | OPEN |

## R09 exact design and execution
- New nominal optimum: n=400,000,000, b=8, total=3,200,000,000, gamma=17/500, wins=11,529,329, test cap=13,800,000, loss cap=2,049,833, Rice r=2, entropy floor=246,494,903, m=246,493,879, raw width=409,087,061, common seed=409,087,060, settings seed/block=114,194,305. Gross=1,971,951,032, net=649,309,532. Compared with R08 net 312,762,017, improvement about 107.6%; not a continuous optimum. Fixed original n=100M option net=314,349,444. Robust n=100M option net=302,041,723. Large 80-billion-round R09 net=29,583,335,328, arithmetic only.
- 9,216 score words, 36,864 packing roundtrips, four malformed cases and 125 voter cases passed. Scaled 8-block/2,048-round controller tested one missing lane, two missing lanes, loss cap, authenticated-record tamper, full direct matrix output and delayed seed. Two agreeing corrupted lanes are an explicit counterexample to unconditional correctness.
- One full 400M-round fixture block: 13,600,000 test outcomes, 2,021,849 losses; code used 8,303,276 of 9,087,061 bits. Two local exact partitions (2^26 and 2^25) yielded identical entire output, kernel times 184.007 and 177.563 s, experiment wall 192.120 s. 22 direct coordinates passed. Output SHA-256 bf9e9895b8461b1193cbcf12b33ea571ae5e321d370f032a79e73c8c48be0844. Same kernel source, not independent hardware fault domains. New test outputs are public deterministic fixtures reproducible by included source and hashes; no bulk byte duplicates or actual private data.
- Full selected settings block: 400,000,000 symbols; seed consumed 112,820,069 bits, 110.168 s kernel; independent count check, old 100,000-symbol exact equality. Different fixture from extraction benchmark.
- Fault theorem: epsilon_total <= epsilon_ideal + 2 p_bad. Pair failure bound 2^-42 and common-mode 2^-39 imply p_bad <= 11*2^-42 < 2^-38; conditional example only. Total <1.956e-11 <2^-35. At 95% with iid sessions, zero observed failures requires over 410.94 billion sessions for a 2^-37 bound; no such testing performed. Hardware reliability and information-flow qualification remain open.
- Geometric pair-count model p0*p2=p1^2 implies false/true >=2 alpha/beta under stated equal-transmission analyzer model. At target q0, d<=1e-9 requires alpha/beta<=0.000493226958447 (rounded upper); at beta=.5 alpha<=0.000246613479224. Higher-pair and other errors must also fit budget. No actual source meets these specifications by evidence here.
- Fixed 23-day horizon implies accepted net rate at most 326.74594 bit/s before processing overhead in this policy; no measured entropy rate or energy efficiency. Physical 100 m/2048 memory-slot/0.6 ns model retained, strict settings earliest 621 ns. New blueprint includes redundant compute and source qualification.
- No new GitHub Actions or Deepnote runs; all added checks were internal Python exact arithmetic and compiled local C++. Earlier external logs retained. Official 4TU metadata verified but no archive bytes obtained in this turn. Actual raw logs for full R09 session would be 60.8 GB and require separate trusted physical acquisition; synthetic full-scale triple session not run.
