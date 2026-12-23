# V11 external solver execution ledger

Repository: `jpk5jm748g-hash/miracle-solver` (public generic QE material benchmark). Standard Ubuntu runner, QE 7.6 as stipulated by the archived workflow, no paid runner. No manuscript or private device inputs published by this workflow.

## Completed recovered evidence
- Static slab relaxation run 49106725867, successful. Artifact 16673298737 (12 atoms): `qe_run_49106725867_public-sic110-slab-3.zip`, SHA-256 b25ed06c0c451098d7b389ff554cf1b748d8db4dd34904d55a929bdefa5140d8.
- Artifact 16673024483 (16 atoms): `qe_run_49106725867_public-sic110-slab-4.zip`, SHA-256 bc00650a08f2e2f743c0399b16a654a3f42be005554a5f0f416d8d6daff38664.
- Both original archives include raw relaxation outputs, inputs and UPF bytes. `advance_v11.py` verifies the ZIP hashes and UPF digests and checks completion markers. Both BFGS jobs converged according to QE's stopping criteria; not rigorous convergence of the physical semi-infinite limit.

## New Gamma response
- First submitted workflow `qe-sic-110-slab-gamma-failed-20261214.yml` had malformed YAML from an unintended string replacement, run 49169895736 (failure, no jobs or outputs). Commit 9dc509aff73d726dd1fc08b75d325b6f11649742; Git blob 08194184f36cd36eb0361da040fbc79d7c752e40. No specialized calculation was executed by the malformed workflow.
- Corrected workflow `qe-sic-110-slab-gamma-20261214.yml`: commit c3d2a64bd9a148e146eaac3a863fee870407bef8, Git blob 754fa85f934767112f2f52a2e731c1f4f8f43708. Run 49170003716. Requested retention 90 days. Both 12/16 atom jobs observed in progress, no available artifacts at latest check (GitHub status `in_progress`, updated_at 2026-12-13T22:04:11Z). No computed force matrix, mode, Born charge, dielectric tensor, linewidth, or finite-q response is asserted from this pending run. Pending raw outputs, versions and artifact IDs are not yet obtainable.
- Run page: https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/49170003716
- Workflow content verified against GitHub blob hashes. Exact original static result archives independent of Actions retention are included. Older 14-day workflow settings not changed.
