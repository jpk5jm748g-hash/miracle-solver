#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1
python code/independent_verify.py > results/verification_stdout.txt
python code/all_slice_canonical_sampler.py > results/all_slice_stdout.txt
python code/two_slice_convexity.py > results/two_slice_stdout.txt
python code/weak_hopping_clusters.py > results/weak_hopping_stdout.txt
python code/finite_density_ring_array.py --outdir results > results/finite_density_stdout.txt
python code/dobrushin_influence_verify.py > results/dobrushin_stdout.txt
python code/trotter_effective_verify.py > results/trotter_effective_stdout.txt
python code/commuting_charge_3d_verify.py > results/commuting_charge_stdout.txt
if [ "${RUN_SLOW:-0}" = '1' ]; then
  python code/signfree_qmc.py --M 3 --warmup 600 --draws 1200 --thin 2 --seed 20261109 --output results/metropolis_trace.json > results/metropolis_stdout.txt
  python code/langevin_one_slice.py --epsilon-W 1.5 --seed 20261109 --output results/langevin_certified.json
  python code/annealed_partition_verify.py > results/annealed_partition_stdout.txt
fi
python code/make_figure.py
python code/make_weak_hopping_figure.py
python code/make_all_slice_figure.py
python code/make_finite_density_figure.py
(cd source && pdflatex -interaction=nonstopmode -halt-on-error fermion_sign_structural.tex >/dev/null && pdflatex -interaction=nonstopmode -halt-on-error fermion_sign_structural.tex >/dev/null)
echo 'CUMULATIVE PROOF-CHECK AND LATEX BUILD COMPLETED; RUN_SLOW=1 RUNS EXPENSIVE EMPIRICAL TESTS'
