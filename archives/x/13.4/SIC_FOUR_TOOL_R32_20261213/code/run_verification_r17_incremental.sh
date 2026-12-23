#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
python code/verify_r10_recheck_r9_grid_fast.py
for script in verify_r10_exact verify_r11_exact verify_r12_exact verify_r13_parity_exact verify_r14_two_phase verify_r15_three_phase verify_r16_exact verify_r17_exact; do
  python "code/${script}.py"
done
printf '%s\n' 'R17 COMPONENT CHAIN PASSED (R9 fast through R17). R1-R8 separately covered by earlier recursive attempt log.'
