# Glauber A56 incremental audit evidence (2026-12-19 KST)
The existing A55 cumulative ZIP is preserved in Drive as two parts with original SHA-256. A56 is a PDF-only continuation; this small evidence archive is not a replacement cumulative ZIP. The existing candidate source archives are referenced by filename and SHA-256, and no original source is removed. 
- source_scan.py recursively lists unique source archives, hashes all enumerated file occurrences, reads NPZ/NPY headers and screens text/PDF pages for relevant anchor and vertex cues.
- source_members.json, source_arrays.json, source_hits.json, source_scan_summary.json: audit results. Duplicate byte-identical archive containers are expanded once. These are retrieval screens, not a formal verification of every statement.
- polarization.py reads the two existing A55 NPZ members and reconstructs all complex entries with four exact rational energy quadratic forms.
- polarization.json retains all 900 rational entries and exact selected-block result.
- build_pdf.py prints the proof and appends it to the original A55 PDF; verify_pdf.py checks every page, existing links and outlines, and prefix identity.
- Mass_Research_File_Inventory_20261219.csv: broad title candidates (not all directly relevant); includes Library and Drive IDs and locations. 
- No external solver was executed or claimed. Original array inputs are in the previously preserved A55 ZIP. Original R99/R08/R2 archives remain in research3; other sources in Library. All exact source-file SHA-256s in source_members.json.
