# Joint closure study after frozen R62 — 25 November 2026 KST

## Exact proved scope
- Read R62 source, Definition 40.1, equations (383)–(390), R42 filter, and the 24 November remaining-obligation audit. Retain R62 unchanged.
- Lemma 1: explicit concatenated Reed–Solomon/Hadamard encoder and total polynomial-time decoder correcting relative error <=1/32. CLOSED.
- Lemma 2: published classical assignment-tester theorem, including efficient proof generation from a satisfying assignment (Ohsaka, ICALP 2025, Thm 2.6); constant independent repetitions amplify rejection of far assignments to >=63/64. CLOSED by established theorem.
- Coherent decoder: |s> -> |d(y)> |s XOR u(d(y))>. Injective isometry and exact decoder-on-encoder identity, including reference entanglement. Exact full-space adjoint identity for classical labels with fixed quantum blocks. CLOSED.
- Theorem 3: supplied scalar spectral representation, norm error <=1/64, evaluator error <=1/128. Simultaneous rational fixed-locality QG-2/3/4, residuals >=1/256 and >=5/256. CLOSED on this class. R42 promise separation >=27/128 on this class.
- Theorem 4: supplied finite rational effect alphabet on fixed b qubits, efficiently computable label, efficient W, norm error <=1/64. Full-space soundness residual >=1/64, encoded completeness residual >=3/128, exact logical recovery. CLOSED on this class. R42 promise separation >=29/128 on this class.
- Computable fixed-size positive blocks quantized by affine PSD repair with error <1/128. CLOSED.
- The term list uses classical assignment tester outputs as a standard proved algorithm; code here does not implement the entire classical PCP theorem. Finite checks are not a proof of asymptotic PCP soundness.
- The physical locality is fixed cardinality of support, not an additional Euclidean nearest-neighbor restriction. T^3 and solid-torus labels and the exact Boolean inclusion-exclusion (Möbius) identity do not imply energy amplification by themselves.

## General input, exact missing link
- The R42 symbolic filter does not furnish either supplied spectral representation for all QMA instances. General phase-estimation readout correctness is a compression to a prepared ancilla subspace, not a decoder guarantee on arbitrary enlarged physical states. Extending it to the full-space inequality without a quantum consistency test is unjustified.
- A uniform bounded-block representation for all QMA sources at this accuracy would give an NP verifier (guess the label, compute the fixed-size effect and compare its least eigenvalue to 1/2). This is a resource-accounting implication, not a proof that such a representation is impossible. Such a representation is stronger than necessary for quantum PCP.
- A new uniform quantum test construction with constant normalized YES/NO separation must be obtained without assuming the very energy comparison to be proved. QG-2/3/4 for general QMA input remain NOT CLOSED; general quantum PCP NOT CLOSED. No 100% solution claim.

## Independent finite checks
See JOINT_FINITE_CHECKS.json and verify_joint_closure.py: 556 code checks over six sizes, 4617 exact scalar grid checks, 64-dimensional physical block example with exact coherent isometry and pullback, 96 2x2 principal-minor checks and 4 exact PSD perturbation checks. The block example uses a toy finite rejection list, not an asymptotic assignment tester implementation. The perturbation checks test the residual algebra, including signed perturbations outside the positive-effect contract.

## Packaging decision
R62 authority remains byte-identical. The single joint paper is appended after page 281 in the combined PDF, so every R62 page retains its original position. The ZIP carries the unchanged R62 package members, new paper and source, code, audit, ledger, and reproduction script. The externally delivered combined PDF is not duplicated inside the ZIP; regenerate it with reproduce_joint.py. The old R62 inner SHA manifest is retained and a new joint manifest covers all payloads. No further numbered research revision is created.
