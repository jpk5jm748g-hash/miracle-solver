# Generic PEC cavity external solver record — R09
Repository `jpk5jm748g-hash/miracle-solver`, branch `generic-pec-cavity-20261214`. Standard free GitHub-hosted Ubuntu runner, Debian bookworm container for attempts 2–6, Meep 1.25.0-2. Generic normalized 1 x 0.8 x 0.5 empty cavity only. No proprietary device geometry/data. Final 5% test set before execution and never relaxed. Harminv estimated growth/decay signs are numerical artifacts for an ideal PEC; no Q claim.

| Attempt | Run ID | Job ID | Workflow commit SHA | Conclusion / cause | Artifact ID | Immutable runner log commit |
|---|---:|---:|---|---|---:|---|
|1|49197018589|151345320697|da0486351ef4f014a1651ace1a9d9fb85c585da8|FAIL missing Ubuntu package|none|47e3d179aeabea2ed4ade56e2aef27d34b20f453|
|2|49197388087|151346524327|daeb9bb32596ffa30844657f42f135284e01b642|FAIL default sh pipefail unsupported|none|e5c92daa7387d4415e6cd534479e4c8c059fc137|
|3|49197531016|151346996019|bb7280302be036d1d92cdee530598b518c1ca339|FAIL missing matplotlib dependency|16711256764|1c5f3c72da9f7f7c4be6da8ab6b6a268921cc4a2|
|4|49197729159|151347645131|b7d4aab33faaf4941922ccb278438f5fb4129c89|FAIL complex JSON serialization; finest frequency error also above threshold|16711371925|fbc41229a01e315b89dba2ea1e9f6070d71d1b9f|
|5|49197893094|151348186131|70bf5597a1c7fe3161179ee72b1187c272ef0da8|FAIL 6.640355% finest-grid error > 5%|16710109896|88d3de1536a63ab573ee99015636f5f8f43eaa2a|
|6|49198372698|151349742357|8625cbaf3d656bf154b8c82d5a33305acdf726f9|SUCCESS 4.106766% at resolution 100|16710683633|8d4fce97cc46246e74105b173c83876a5eb4b659|

Success run: https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/49198372698 . All six original workflows reconstructed exactly and verified against Git blob SHAs in `workflows/workflow_blob_validation.json`. Raw artifacts (attempts 3–6) downloaded and verified against provider SHA-256, including success internal checks. Retention 90 days; success expiry 2027-03-14T02:25:58Z. Original full runner logs fetched and committed to immutable refs above at `verification/pec-20261214/job-<job ID>.log`. Local direct raw download blocked; whole runner logs are retained in GitHub, while available original solver/install logs, data, and source are in the cumulative ZIP. No local byte copy of complete runner-level logs claimed. First two attempts produced no artifact.

| Resolution | Frequency | Relative error |
|---:|---:|---:|
|20|0.6616681976056227|17.3318307663%|
|40|0.7235385695949555|9.6018077719%|
|60|0.747241756956487|6.6403550207%|
|80|0.7597711886842319|5.0749402309%|
|100|0.7675203620909046|4.1067661809%|

Exact reference 0.8003905296791061. Resolution 60 repeated with symmetry agrees within 6e-15. This is a coarse generic benchmark acceptance, not a certified continuum error, device full-wave computation, or material Q verification. R08 ngspice benchmark retained separately.
