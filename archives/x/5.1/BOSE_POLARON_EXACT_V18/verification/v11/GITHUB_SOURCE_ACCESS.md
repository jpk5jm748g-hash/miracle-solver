# 2026 Cambridge dataset availability check

Actual public-source-only GitHub Actions execution on 1 December 2026 KST.
Repository: https://github.com/jpk5jm748g-hash/miracle-solver
Commit: `5af11d819a69434203485cdc132f0b8968ba8966`
Run: https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46513754052
Job ID: `142183683047`; run and job status completed/success (availability check only).
Workflow: `.github/workflows/cambridge-public-data-availability.yml`
Runner specified: ubuntu-latest. No unpublished research or private data included in this public workflow.

Actual response summary from job log (2026-11-30 21:09:50 UTC):
- DOI resolver `https://doi.org/10.17863/CAM.134561`: HTTP 404.
- DataCite `https://api.datacite.org/dois/10.17863/CAM.134561`: HTTP 404.
- Handle `https://doi.org/api/handles/10.17863/CAM.134561`: HTTP 404.
- Cambridge item API `https://api.repository.cam.ac.uk/server/api/core/items/7deefd35-544c-47d2-9705-34d2509f472d`: HTTP 200; article identity, article DOI CAM.134979, and handle 1810/408826.
- Cambridge discover query CAM.134561: HTTP 200; returned the article and unrelated records, not the target dataset.
- Cambridge discover exact article title: HTTP 200; returned article item 7deefd35-544c-47d2-9705-34d2509f472d.

No bytes of the 2026 experimental dataset were acquired. The article's Cambridge page confirms a relationship to the data DOI; the article record is not the data record. The 2025 public measurement archive previously acquired in V10 is retained unchanged. No specialized external numerical solver was required for the V11 integer certificates, which ran locally with NumPy/Python and a separate SciPy proposal/cross-check.
