# Fermion sign problem R22 cumulative research

Authority PDF: 170 pages (163 parent + 7 R22). All original source files and validation data retained, apart from replacement of the old authority PDF by the page-preserving cumulative PDF. `source/r22_supplement.tex` compiles independently with pdflatex. `AUDIT_R22.md` contains scope and execution ledger.

Run the small regression from archive root:

```sh
OPENBLAS_NUM_THREADS=1 python code/verify_r22.py
python code/verify_sign_r22.py
sha256sum -c SHA256SUMS.txt
```
Run the hash check before running code that regenerates output files. The first script uses finite-size reference tables, not the certified production budget. It regenerates its JSON output; run it in a copy if preserving the exact original log hashes. No external solver is needed for the new checks. Existing source requirements and previous runs retained.
