# Quantum PCP R59 — exact local proof ledger

**Date (KST):** 2026-11-20  
**Author:** Han Jae Jun, Chungnam National University  
**Authority:** R58 cumulative source; new independently checked `R59_ADDITION.tex`; full archived R10 original PDF.

## R59.1 — Gershgorin local norm certificate: CLOSED

For an explicitly listed rational Hermitian k-site matrix H, the row expression
L=max_i(|Re H_ii|+sum_{j != i} (|Re H_ij|+|Im H_ij|)) is a rational certifiable upper bound on ||H||. No real-number oracle, numerical eigensolver, or many-body diagonalization is used.

## R59.2 — Exact Gaussian local Taylor remainder: CLOSED

With sigma rational >=0, R=sigma L^2, q=m+1>=max(1,ceil(6R),ceil(log2(1/eta))), 0<eta<=1,

C_m=I-sum_{j=0}^m (-sigma H^2)^j/j!, B=I-exp(-sigma H^2),

||C_m-B|| <= R^q/q! <= 2^-q <=eta.

The operator inequality follows from the scalar Taylor remainder for exp(-x) on [0,R] and the spectral theorem. The rational PSD repair D=(C_m+eta I)/(1+2eta) is exactly a positive contraction; errors are <=2eta/(1+2eta). The same proof handles B=exp(-sigma H^2).

**Runtime qualifier:** fixed k and polynomially bounded numerical R and log(1/eta); otherwise do not claim polynomial-time in the binary bit-length of sigma.

## R59.3 — R58 local Gaussian accuracy-premise discharge: CLOSED conditional on source energy inequalities

For all local Gaussian input effects given via explicit rational local generators, the R58 *local matrix norm approximation* contract is no longer an external assumption. With eta=delta/256, exact rational nonnegative convex weights, and a given-certified source K-C_F >=delta I and V*K V<=U_F, 0<delta<=1/16, the deterministic R58 compiler outputs M=ceil(4max(h-1,1)/delta) nonzero rational k-local positive contractions. It preserves global physical-state soundness >=203delta/320 and exact encoded completeness.

The source QG-3/QG-4 inequalities and availability of local Gaussian decomposition are explicitly NOT derived from arbitrary QMA inputs. A global Gaussian exp[-sigma(sum_j H_j)^2] is NOT replaced by a sum of bounded-locality terms.

## R59.4 — Explicit Gaussian one-/two-local noncommuting example: CLOSED

Physical qubits 2, logical qubits 1; f=1-exp(-1/4), F=f|1><1|, V|x>=|x0>, D=partial trace over qubit 2. Define

B_+=I/8+(f/2)P_1+(1/64)X_1,
B_-=I/8+(f/2)P_1-(1/64)X_1+(1/16)P_2.

The effects are noncommuting and between (7/64)I and (45/64)I, so positive contractions. Their mixture K satisfies the *exact* global identity K-C_F=I/32+P_2/32 >=I/32, and U_F - V*K V=I/32. This is an analytically established source certification, not a presumed numerical eigenvalue.

Use sigma=1/4, q=15, m=14, eta=1/8192, weights 1/2 and 1/2. The exact rational Taylor error is 1/1404104661094367232000, much smaller than eta. The R58 compiler produces 128 nonzero rational positive effects, in quotas (64,64), with nonzero commutator. Direct certified rational enclosures for the actual (transcendental) Gaussian source F yield:

- Full-space QG-3 residual >=198115755545964970491887/6401781184816251666432000 (>203/10240).
- Encoded QG-4 residual >=20585/656544 (>0).

`verify_r59.py` reconstructs all matrices, verifies every principal minor of both output effects, and checks the exact rational bounds. `R59_GAUSSIAN_INPUT.json` and `R59_GAUSSIAN_OUTPUT.json` are serializable input/output data.

## Provenance and verification

- `verify_r59.py`: PASS (exact rational; finite-dimensional instance + analytic Taylor proof).
- `verify_r58.py`: PASS (precursor code).
- R59 standalone PDF: 6 A4 portrait pages; includes R58 theorem/proof as appendix for self-contained R58 interface.
- R59 cumulative PDF: 270 A4 portrait pages; new section R59 is pages 197–199.
- LaTeX labels: 912 total, 912 unique; R58 source carried 896, R59 adds 16.
- Last 70 cumulative pages match the previous R58 cumulative last 70 pages when rendered; the original R10 archival PDF is retained byte-for-byte in the ZIP.

## Exact outstanding interface (NOT CLOSED)

For every arbitrary QMA-hard Local Hamiltonian source, construct a uniform deterministic polynomial-time fixed-k local convex mixture and full-state source gap delta>0 with encoded completeness and a suitably represented decoder. Local Gaussian precision certification and rounding do not supply this mixture or prove general constant-relative-gap Quantum PCP.
