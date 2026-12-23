# Frozen R62 and joint closure study (2026-11-25 KST)

Start with QPCP_JOINT_CLOSURE_20261125.pdf (6-page English paper), followed by JOINT_PROOF_LEDGER.md. The original R62 cumulative PDF and source are unchanged. The joint report establishes QG-2/3/4 together on the explicitly supplied scalar and bounded-quantum-block classes; it does not claim to solve the general conjecture.

Requirements: Python 3.10+, SymPy and PyMuPDF for checks and combined PDF; TeX Live with latexmk, amsmath, amsthm, mathtools, geometry, booktabs, microtype, xcolor, hyperref for compiling the independent joint report. Run `python reproduce_joint.py --compile --checks` from the extracted ZIP. The old R62 source can be built separately according to README_R62.md. The entire classical assignment tester is invoked as a published theorem, not distributed as implemented code. The joint checks use a finite toy predicate list only.

The combined PDF is distributed separately to avoid duplicating the complete 281-page authority inside the ZIP. Running reproduce_joint.py regenerates the combined PDF, preserving the 281 original pages and appending the six new pages. Verify joint payload integrity with `sha256sum -c JOINT_INTERNAL_SHA256.txt`; verify the original R62 payloads with `sha256sum -c R62_INTERNAL_SHA256.txt`.
