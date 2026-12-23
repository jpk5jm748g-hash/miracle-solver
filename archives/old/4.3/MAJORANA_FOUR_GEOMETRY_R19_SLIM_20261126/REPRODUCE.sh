#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
for script in majorana_verify.py spinful_verify.py r04_verify.py r05_verify.py r06_verify.py r07_verify.py r08_verify.py r09_verify.py r10_verify.py r11_verify.py r12_verify.py r13_certify.py r14_r17_verify.py r18_verify.py r18_controls.py r19_branches.py r19_global_certify.py r19_wire_certify.py r19_bath_verify.py; do
  echo "[RUN] ${script}"
  python "$script" >/dev/null
  echo "[PASS] ${script}"
done
python r11_figures.py >/dev/null
python r12_figures.py >/dev/null
python r17_figures.py >/dev/null
python r18_blueprint.py >/dev/null
python r19_blueprint.py >/dev/null
latexmk -pdf -interaction=nonstopmode -halt-on-error -silent manuscript.tex >/dev/null
for src in device_josephson_seam.tex device_spinful_nanowire.tex device_readout_connectivity.tex device_parity_ring_R05.tex device_readout_R06.tex device_thermal_parity_R07.tex device_parent_embedding_R08.tex device_r09_bdg_poisson.tex device_r10_3d_poisson.tex; do
  pdflatex -interaction=nonstopmode -halt-on-error "$src" >/dev/null
done
python device_r11_em_london.py >/dev/null
python - <<'PY'
import runpy
runpy.run_path('assemble_blueprint.py',run_name='__main__')
import fitz
for file,pages in [('manuscript.pdf',83),('device_blueprint_A4.pdf',19)]:
    d=fitz.open(file)
    assert len(d)==pages,(file,len(d),pages)
    for i,page in enumerate(d):
        assert abs(page.rect.width-595.27559)<.04,(file,i)
        assert abs(page.rect.height-841.88976)<.04,(file,i)
print('PASS: all 19 programs, 83-page manuscript, 19-page device drawings')
PY
