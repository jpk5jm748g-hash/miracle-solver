.PHONY: all proof check figs pdf clean
all: proof check pdf
proof:
	python src/certify_R22_flux_surface.py
	python src/certify_R22_trivial_bundle.py
	python src/check_R22.py
	python src/certify_R21_flux_line.py
	python src/check_R21_auxiliary.py
	python src/certify_R20_interfaces.py
	python src/certify_R19_interfaces.py
	python src/certify_R18_corners.py
	python src/certify_R18_curvature.py
	python src/certify_R17_half_flux.py
	python src/certify_R17_inversion.py
	python src/certify_R16_momentum_blocks.py
	python src/certify_R14_three_interfaces.py
	python src/certify_R15_robust_interfaces.py
	python src/certify_R12_spectral_filter.py
	python src/certify_R11_local_trace.py
	python src/certify_R10_twist_triplet.py
	python src/certify_R09_crossing.py
	python src/certify_R09_thermodynamic_inputs.py
	python src/certify_exact_bareiss.py --out results/certified_exact_bareiss.json
	python src/certify_inertia.py --dps 90 --out results/certified_inertia_2x3.json
	python src/certify_quartet_exact.py --out results/certified_quartet_exact.json
	python src/certify_disorder_sharp.py --out results/certified_disorder_refined.json
	python src/certify_pi_flux_exact.py --out results/certified_pi_flux_exact.json
	python src/certify_R03_disorder.py --out results/certified_R03_disorder.json
	python src/certify_R04_parity_flow.py --out results/certified_R04_parity_flow.json
	python src/certify_R05_inversion_pinch.py --out results/certified_R05_inversion_pinch.json
	python src/certify_R06_R07.py
check:
	python src/diagnose_R16_static.py
	python src/test_R06_R07_numeric.py
	python src/test_all.py
	python src/test_flux_rank.py
	python src/test_R04_rational_matrix.py
figs:
	python src/make_figures.py
	python src/make_R03_figure.py
	python src/make_R04_figure.py
pdf:
	latexmk -pdf -interaction=nonstopmode -halt-on-error Main.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error Supplement.tex
	python src/build_R27_authority.py
clean:
	latexmk -c Main.tex
	latexmk -c Supplement.tex

proof_r09:
	python src/certify_R09_crossing.py

proof_r23:
	python src/check_R23_reported.py
	python src/certify_R23.py

proof_r24:
	python src/check_R24.py
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/diagnose_R24_3x5.py

proof_r25:
	python src/check_R25.py

proof_r26:
	python src/check_R25.py
	python src/check_R26.py

proof_r27:
	python src/check_R25.py
	python src/test_all.py
	python src/check_R27.py
