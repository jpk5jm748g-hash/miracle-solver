from pathlib import Path
import json, hashlib, time, shutil, re
from datetime import datetime
P=Path(__file__).resolve().parent
q=json.loads((P/'quantum_projected.json').read_text())
e=json.loads((P/'electrode_fd.json').read_text())
s=json.loads((P/'sensor_thermal.json').read_text())
r=json.loads((P/'regressions.json').read_text())
g=e['grid_results']
gfin=g[-1]
assert len(g)==4
assert len(q['physical_static_R43_duration_model_64_probabilities'])==64
assert len(q['physical_static_optimized_model_64_probabilities'])==64
assert all(x['status']=='PASS' for x in r)
prev=Path('/mnt/data/r47_work')
sections=[f'R{x}_section.tex' for x in range(38,48)]
sections.append('UNCERTAINTY_R47_CUMULATIVE.tex')
shas={x:hashlib.sha256((P/x).read_bytes()).hexdigest() for x in sections}
assert all((prev/x).is_file() and (P/x).read_bytes()==(prev/x).read_bytes() for x in sections)
from subprocess import run
p=run(['pdfinfo',str(P/'UNCERTAINTY_R48_CUMULATIVE.pdf')],capture_output=True,text=True,check=True)
import re
pages=int(re.search(r'Pages:\s+(\d+)',p.stdout).group(1))
assert pages==200
tex=(P/'UNCERTAINTY_R48_CUMULATIVE.tex').read_text()
nrefs=len(re.findall(r'\\bibitem(?:\[[^\]]*\])?\{',tex))
assert nrefs>=53
log=(P/'UNCERTAINTY_R48_CUMULATIVE.log').read_text(errors='replace')
unresolved=[x for x in log.splitlines() if re.search(r'(undefined references|Citation .* undefined|Reference .* undefined|Label .* multiply defined)',x)]
assert not unresolved,unresolved[:5]
audit={
 'timestamp':'2026-10-13 (KST)',
 'previous_cumulative_source_preserved':True,
 'previous_source_sha256':shas,
 'cumulative_pdf_pages':pages,
 'bibliography_entries':nrefs,
 'prior_regression_total':len(r),
 'prior_regression_pass':sum(x['status']=='PASS' for x in r),
 'new_recomputations':['compute_finite_electrodes.py','compute_quantum.py','compute_sensor_thermal.py'],
 'max_3D_FD_stencil_rel_residual':gfin['max_3D_FD_normalized_residual'],
 'finite_patch_count':480,
 'grid_sizes':[x['grid'] for x in g],
 'grid_frequencies_MHz':[[z*1000 for z in x['calibration']['Floquet_secular_fraction']] for x in g],
 'grid_field_energy_J':[x['calibration']['mesh_averaged_electric_energy_J'] for x in g],
 'same_annulus_readout_DeltaQ_over_e':s['finite_annulus_weighting_mode'],
 'coulomb_norm_allowed_rate_rad_per_s':q['conditional_full_space_operator_bound_rad_s']/2**0.5,
 'R43_target_peak_rate_rad_per_s':q['R43_required_angular_peak_rad_s'],
 'reference_angular_modes':q['angular_mode_convergence'],
 'reference_64_syndromes':{'allplus_reference':q['ideal_bell_input_allplus_R43_duration'],'allplus_duration_only_optimized':q['ideal_bell_input_allplus_optimized_duration']},
 'reference_trace_residual':s['R45_residual_trace_norm_budget'],
 'readout_only_p_limit':s['readout_only_independent_flip_error_per_stabilizer_max'],
 'passive_thermal_Tmax_K':s['max_passive_Gibbs_temperature_K_for_6x_pure_3D_ground_prep_at_entire_R45_residual'],
 'full_3D_retarded_Maxwell_material_loss_certified':False,
 'full_3D_PauliFierz_bosonic_modes_transported':False,
 'experimental_preparation_99percent_six_syndromes_certified':False
}
(P/'validation_summary_certificate.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False))
mesh='\n'.join(f"| {'×'.join(map(str,x['grid']))} | " +' / '.join(f"{1000*z:.4f}" for z in x['calibration']['Floquet_secular_fraction']) + f" | {x['calibration']['mesh_averaged_electric_energy_J']:.7e} |" for x in g)
md=f'''# R48 통합 수학·수치·하드웨어 감사 보고서

**기준 날짜:** 2026-10-13 (KST)  
**저자 표기:** Mr.K  
**파일:** `UNCERTAINTY_R48_CUMULATIVE.tex`, `UNCERTAINTY_R48_CUMULATIVE.pdf`  
**기존 R1–R47의 본문 보존:** 기존 R38–R47 `.tex` 및 R47 통합 원고 원본 해시 일치.  
**200쪽 단일 PDF / 참고문헌 {nrefs}개 / 기존 회귀검사 {len(r)}개 PASS / R48 신규 계산 코드 3개 재실행 PASS.**

## 신규 직접 검증 결과

1. **실제 3D 스칼라 유한전극 경계값 문제:** 반경 0.5a–30a, 높이 ±2a, 12방위×12반경×8수직 분할로 각 반경/상하 벽에 480개 전극 패치. Fourier 분해는 3D 유한차분 스텐실과 동치이며 마지막 격자 잔차 `{gfin['max_3D_FD_normalized_residual']:.3g}`. 1 GHz 시간 조화 curl Maxwell 계산은 아님.
2. **3상 양성자 국소 포획:** 반회전 대칭으로 묶은 동일 3상 위상 0,π/3,2π/3 보정 전극을 사용하여 두 RF 전기장 영점을 수치적으로 복원. 선형 Floquet 근사는 마지막 격자 `{', '.join(f'{1000*x:.3f}' for x in gfin['calibration']['Floquet_secular_fraction'])}` MHz. 격자 간 차이가 남아 완전 수렴 아님.
3. **실물 Coulomb 전이:** R46–R47 유한 원통 Green Fourier 직접 재적분. m=1 `3.370920902348834e-8 E_C`, m=3 `1.296944409e-9 E_C` 등. 11개 각모드·고정 횡방향 모형에서 R43 시간 목표 전이 `{q['angular_mode_convergence'][-1]['P_at_T_target']:.6%}`, 잘못된 전이 `{q['angular_mode_convergence'][-1]['P_at_T_wrong']:.6%}`. 실제 photon/phonon 전체 모드 해는 아님.
4. **기존 최적 구동과 실물 결합의 충돌 (정리):** R46 Coulomb 상계에서 기준 조건부 `u_max={q['conditional_full_space_operator_bound_rad_s']/2**0.5:.9g} rad/s`, R43 필요 `u_peak={q['R43_required_angular_peak_rad_s']:.9g} rad/s`. 후자가 전자의 약 `{q['R43_required_angular_peak_rad_s']/(q['conditional_full_space_operator_bound_rad_s']/2**0.5):.4f}`배. 따라서 기존 R43 진폭 파형을 **동일 Coulomb 분기 구동만으로는 그대로 구현 불가** (다른 구동의 보편적 불가능 증명 아님).
5. **영간격 분할 전극 에너지 발산 (정리):** 반무한 평면 경계 전압 점프 `ΔV ≠ 0`이면 절단 반경 ε→0에서 정전기장 에너지가 엣지 길이당 `ε0|ΔV|²/(2π) log(ℓ/ε)`로 발산. RF 시간평균은 절반. 마지막 격자에서 전압 점프 약 0.108998 V, 계수 `8.371e-15 J/m` (ln당). 이상적인 불연속 금속 경계에서는 메쉬 전체 에너지를 유한 물성 손실로 사용 금지.
6. **64개 실제 회로 기준 측정 결과:** 3 Bell 쌍의 6개 안정자 정합성 64개 행렬 프로젝트 정밀 계산; 이상적 회로에서는 all-plus=1. 물리적 고정 Coulomb 각모드 기준 게이트에서는 원래 R43 시간에 all-plus=`{q['ideal_bell_input_allplus_R43_duration']:.9g}`, 시간만 최적화한 펄스에서 `{q['ideal_bell_input_allplus_optimized_duration']:.9g}`. 이는 기준 회로의 결과이지 하드웨어 성능이 아님.
7. **같은 유한 원통 판독 전극:** 양성자 이동에 따른 가중 전하 대비는 네 격자에서 마지막 `{s['finite_annulus_weighting_mode'][-1]['charge_contrast_e']:.6g} e` (미수렴; 이전 R42 박스 센서와 다름). 독립 Gaussian 검출잡음과 이상적인 다른 채널을 전제로 잔여 예산 0.00181089만 readout에 할당하면 개별 라벨 오판독 `p ≤ {s['readout_only_independent_flip_error_per_stabilizer_max']:.10g}`, 마지막 격자 센서 `σQ/e ≤ {s['required_sensor_sigmaQ_e_at_finest_calculated_weighting_mode']:.8g}`.
8. **ancilla 준비 검산:** 양성자 선형국소 세 모드가 Gibbs 평형 300K라면 motional ground probability/ancilla `{s['thermal_Gibbs_ground_populations']['300.0']['calibrated_single_proton_3d_ground_prob']}`. 6번 순수 운동 바닥상태를 독립 수동열준비해야 한다면, 잔여 0.00181089 예산 전체를 preparation에 쓰는 극한 온도 `T≤{s['max_passive_Gibbs_temperature_K_for_6x_pure_3D_ground_prep_at_entire_R45_residual']:.8g} K`. 활성 냉각·다른 인코딩·비열상태에는 적용 불가.
9. **손실과 무조건적 3D 인증:** Cu 기준 도전율 5.8×10⁷ S/m의 1GHz 피부깊이 `δ={s['nominal_copper_RF_skin_depth_m']*1e6:.6f} μm`. 완전 도체 Dirichlet 모형만으로 금속 내부 Joule 손실, 복사·포논·유전손실, 포트 반사 및 bosonic 공액장을 측정/계산하지 못함. 유계 Lindblad 가정에서 `ε_bath≤2∫Σ||L_j||²dt`는 검증된 충분조건. **물리 소산 상수가 확보됐다는 뜻 아님.**

## 3D 격자별 독립 계산

| 격자 | 세 가지 Floquet 진동수 (MHz) | 메쉬 정전기장 에너지 진단 (J) |
|---|---|---|
{mesh}

**에너지 값은 격자에 따라 증가하므로 수렴 인증이 아니라 발산 정리의 진단값입니다.**

## 아홉 과제 최종 판정

| 과제 | R48 실제 수행 | 아직 미완성인 정확한 연결 |
|---|---|---|
| 1 유한전극 3D Maxwell | 480패치 유한차분 3D Laplace + 4 메쉬 | 유한 두께/간격 금속, 전파 curl Maxwell 포트 응답 |
| 2 Maxwell–전자–양성자–광자 | 기존 R46–R47 Coulomb 적분 + 3/7/11 각모드 전파 + Pauli–Fierz 정식화 | 전체 transverse photon 및 실제 금속 bath의 동일모델 시뮬레이션 |
| 3 3상 RF 안정 및 패리티 | 대칭 전극·두 영점 보정·Floquet monodromy | 비선형/양자 안정성, 실제 속도 제한 반회전 구동 |
| 4 12 CNOT | 정적 Coulomb 12회 + 64 outcomes 전파 | 새로운 실제 제어 파형에 대한 고충실도 물리적 12 게이트 |
| 5 전체 모드 누설 | 유지 각운동 절단 3/7/11 모드 대조, 정적 전자공간 norm bound | 모든 방사·횡·양성자·광자 모드 상계 |
| 6 손실 | 이상적 전극 엣지 발산 정리, IACS Cu, Lindblad 목표율 | 유한갭·두께·실제 금속·유전·포논·방사 스펙트럼 |
| 7 ancilla 준비·판독 | 동일 원통 가중전위, 64라벨 readout, Gibbs 검산 | 실제 냉각·초기화·센서 잡음·역작용 |
| 8 instrument | 64개 이상 안정자 측정 Projector, 특정 Coulomb 회로의 64 결과 | 실제 모드의 prep/gate/bath/readout 다 포함한 diamond/trace norm ≤0.01 |
| 9 독립 수렴 및 공차 | 4개 3D 격자 + 기존 회귀검사 + 수치 잔차 | 실제 gap+edge+material, full wave, photonic cutoff 수렴 |

## 회귀·문서 감사

- 기존 R39–R47 16개 스크립트의 명시적 결과: **{len(r)} PASS**, 실패 0, 초과 0. 상세 로그 `regressions.json`.
- R48 계산 재실행 파일: `compute_finite_electrodes.py`, `compute_quantum.py`, `compute_sensor_thermal.py`; 출력 `electrode_fd.json`, `quantum_projected.json`, `sensor_thermal.json`.
- 기존 R38–R47 개별 LaTeX 및 R47 통합 원본: SHA-256 일치. 상세 해시 `validation_summary_certificate.json`.
- PDF **{pages}쪽**, LaTeX 참고문헌 **{nrefs}개**, 미해결 인용/라벨 관련 로그 0. 이전 섹션의 경미한 overfull 메시지는 남아 있을 수 있음.
- 재료/온도/포트/고정단편의 미제공 물성치를 임의의 유리한 값으로 대체하지 않음.

## 증명 판정

**CLOSED (R48의 명시된 수학 모델 한정):** 이상적 영간격 전극의 에너지 발산, 동일 정적 Coulomb actuator의 기준 펄스 진폭 불충족, 6 Bell-안정자 프로젝터의 64개 라벨 항등식, 유계 Lindblad 전달 상계.

**NOT CLOSED:** 동일한 제조 가능한 **유한간격·유한두께·실제 재료**의 **3D 완전 Maxwell–Pauli–Fierz–phonon** 모델에서 조건부 CNOT을 물리적으로 실현하고 준비·손실·판독까지 포함한 `d_instr ≤ 0.01` 전칭 인증. 현재 결과를 최종 99% 실물 성공률로 읽어서는 안 됨.
'''
# thermal JSON sometimes dict structure; ensure formatting consistent
(P/'AUDIT_MASTER_KO_R48.md').write_text(md)
readme='''# R1–R48 누적 연구 패키지 (단일 통합 논문)

**논문 본문:** `UNCERTAINTY_R48_CUMULATIVE.pdf` (200쪽), LaTeX 소스 `UNCERTAINTY_R48_CUMULATIVE.tex`.  
**새 연구 본문:** `R48_section.tex`, 기존 `R38_section.tex`–`R47_section.tex` 전부 보존.  
**전수감사:** `AUDIT_MASTER_KO_R48.md`, `validation_summary_certificate.json`, `regressions.json`.  
**재현코드:** `compute_finite_electrodes.py`, `compute_quantum.py`, `compute_sensor_thermal.py`; `plot.py`.  
**새 그림:** `R48_Floquet_mesh`, `R48_Modal_transitions`, `R48_Patch_energy`, `R48_Passive_prep`의 PDF/PNG.  

권장 실행 순서: `python compute_finite_electrodes.py`, `python compute_quantum.py`, `python compute_sensor_thermal.py`, `python plot.py`, `latexmk -pdf -interaction=nonstopmode UNCERTAINTY_R48_CUMULATIVE.tex`. 해당 환경에 Python의 numpy, scipy, matplotlib, LaTeX 등이 필요합니다.

**상태:** 3D 준정전 전극 문제, 국소 Floquet, 정적 Coulomb 각모드, sensor 및 Gibbs 기준 계산은 수행됨. 전체 광자·재료손실·실물 12-CNOT과 6-안정자 측정 99% 인증은 미완료. 전극 경계 전압 불연속의 수학적 전기장 에너지 발산을 신규 정리로 추가함. 실험으로 확인하지 않은 물성은 인증값으로 기재하지 않음.
'''
(P/'README_KO_R48.md').write_text(readme)
print('AUDIT',len(md),'README',len(readme),'refs',nrefs,'pages',pages,'regression',len(r),'ok')
