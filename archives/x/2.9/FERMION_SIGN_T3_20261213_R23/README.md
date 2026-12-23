# Fermion sign problem R23 cumulative research

Authority PDF: 177 pages (170 verified parent + 7 R23). Existing source, code and raw data retained. New English supplement is `source/r23_supplement.tex`, independently compilable with `pdflatex` twice. Scope and execution ledger: `AUDIT_R23.md`.

Verify before regenerating outputs:

```sh
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 python code/verify_r23.py
python code/verify_sign_r22.py
```

The four-site regression uses deliberately small path budgets and fixed perturbed finite-size reference tables. Two-site regression tests the path moment and prescribed root budget. Production-scale tables and finite-bit implementation are not claimed. Run in a copy to preserve archived hashes. No new specialist external run; earlier records retained.
