# Public generic SiC Quantum ESPRESSO benchmark — executed, failed

Observed on 2 December 2026 KST. Repository `jpk5jm748g-hash/miracle-solver` (public); branch `qe-bulk-sic-benchmark-20261202`. Main was not modified. Ubuntu 24.04 standard hosted runner, 2 MPI ranks, 20-minute timeout, artifact retention 14 days. Only generic public bulk SiC inputs/workflow committed; no unpublished manuscript, unique theoretical results, or private research data uploaded.

## Attempt 1
- Commit: `1d0bb3ce853b64473b208031aea81d3d7229db38`; workflow blob `3700c432e09aa235d66f6fe04c71f309db8060c9`.
- Run: https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46760460842 ; job 143047364907; completed failure.
- QE installation succeeded (Ubuntu package quantum-espresso 6.7-2build4). Both UPF downloads completed. Carbon element name in the published UPF is `element=" C"` rather than `element="C"`; the exact-match grep exited 1. SCF/DFPT step skipped. Artifact ID 15546497171 contained version information only (297 bytes); log reported archive SHA256 `f8ef2d80374ce2132cbe60b24582c2d9595a476e6456227f1bf81679b131cff3`. This first artifact was not downloaded into this package.

## Attempt 2 (header fix)
- Commit: `15df3bbd75921cac079949cb96000a73e4f48d20`; workflow blob `d01e19e230abb3aab7f72d1a533cf199e227f8bd`. Included workflow byte-for-byte matches Git blob SHA1.
- Run: https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46761605795 ; job 143051366607; completed failure.
- Installation and pseudopotential download/validation/hash steps succeeded. Solver started: `Program PWSCF v.6.7MaX`, 2 MPI ranks. After reading input and reporting program dimensions, `*** buffer overflow detected ***: terminated`; `Program received signal SIGABRT`; backtrace includes `__snprintf_chk`; MPI rank 0 aborted, exit 134. Root cause inside runtime/binary not independently diagnosed. No converged SCF, DFPT skipped, no dielectric/Born charge/phonon result. The 80 Ry / 8 mesh case was not reached.
- Artifact ID 15548047554 downloaded, original ZIP included. SHA256 `c7a082501a6210041c0eae7e754c0451c26f635e8c4cbc0d029857e10966263b`, exactly matches the GitHub upload log. Contains original SCF input, partial SCF output, phonon input, pseudopotential hashes, version file. No fabricated solver output. Full remote job log inspected via connector; the archive does not contain a copy of the entire job log; job-log evidence is summarized here.
- UPF PBE ultrasoft public source: https://pseudopotentials.quantum-espresso.org/legacy_tables/ps-library/si and https://pseudopotentials.quantum-espresso.org/legacy_tables/ps-library/c. Hashes as in actual artifact: C `f3538158e59976e2d05079f4b7bdf890ee0c40d3bc3f4c49198762049cc80037`, Si `669fb75395a9d26973b0ea1ce8223bbcb30d3396c5d48bf5e794d1243c52375a`.

A compatible independently versioned solver build is required before retry. Even successful bulk SCF/Gamma DFPT would only provide initial convergence evidence, not a complete nonlocal surface/anharmonic/many-body response. No physical material result from either run was used in V5. No paid runner was requested; billing information was not independently inspected. No further job was submitted in this revision.
