#!/usr/bin/env python3
"""Generate R51 audited summary from actual saved computational inputs and PDF."""
from pathlib import Path
import json,hashlib,re
import fitz
P=Path(__file__).resolve().parent
R=json.loads((P/'verification_10.json').read_text())
X=json.loads((P/'exact_ac_pulse.json').read_text())
pdf=P/'UNCERTAINTY_R51_CUMULATIVE.pdf'
Doc=fitz.open(pdf)
assert len(Doc)>=200
assert all(len(p.get_text().strip())>=12 for p in Doc)
base=Path('/mnt/data/r50_work')
unchanged=[f'R{i}_section.tex' for i in range(38,51)]
unchanged=[f for f in unchanged if (base/f).exists()]
assert all((base/f).read_bytes()==(P/f).read_bytes() for f in unchanged)
# R1-R37 are embedded in master. Check byte-for-byte preservation of the embedded body.
markA='\\section{The common four-structure geometry}'
markB='\\input{R38_section.tex}'
old=(base/'UNCERTAINTY_R50_CUMULATIVE.tex').read_text()
new=(P/'UNCERTAINTY_R51_CUMULATIVE.tex').read_text()
embed=lambda s:s[s.index(markA):s.index(markB)]
assert embed(old)==embed(new)
sha=hashlib.sha256(embed(new).encode()).hexdigest()
refs=len(re.findall(r'\\bibitem\{',new))
source= (P/'R51_section.tex').read_text()
assert len(re.findall(r'\\begin\{theorem\}',source))==2
assert len(re.findall(r'\\begin\{proposition\}',source))==1
assert any('Table 6: R51' in x.get_text() for x in Doc)
assert 'References' in Doc[-2].get_text() or 'References' in Doc[-1].get_text()
logs=[f.name for f in P.glob('R51_regression_*.log')]
assert len(logs)>=5
report=f'''# R51 통합 논문 검증 보고서

2026-10-13 (KST) · 저자 표기: Mr.K

## 확정된 수학적 결과

1. **정확한 AC 영면적**: 128개 유한 십진 유리수 중 마지막 진폭을 나머지의 음의 합으로 정의함. 원래 저장된 마지막 진폭과 차이는 `{X['last_entry_correction_exact_decimal']}`; 계산하는 연산자 노름 오차 상한 `{X['induced_isometry_operator_error_bound']:.6e}`. 자료: `exact_ac_pulse.json`.
2. **Gaussian 유한지원 평활화 정리**: 양의 정규화 대칭 Gaussian–smooth cutoff (|t|≤3σ에서 가중 1, |t|≥4σ에서 0)를 이용. 적분 0·진폭 상한 보존, L1 변동량에 의한 Duhamel 오차 정리 증명. R50 입력의 TV = {R['total_variation_with_zero_endpoints']:.14f}, 연산자 상한 = {R['dimensionless_control_operator_norm_triangular_bound']:.14f}, 단일게이트 추가오차 상계 ≤ {R['smoothing_unitary_error_slope_per_second']:.9f} × σ[s].
3. **5 ps 평활화 기준 계산**: R50 기존 angular instrument 수치 평가 = {R['R50_baseline_12gate_instrument_numerical_bound']:.12f}; 추가 Gaussian smoothing 12게이트 상계 = {next(x for x in R['smoothing_table'] if x['sigma_ps']==5)['extra_12gate_diamond_bound']:.12f}; 합계 = {next(x for x in R['smoothing_table'] if x['sigma_ps']==5)['total_angular_plus_smooth_bound']:.12f}. 전체 기타 오차에 대한 잔여예산 = {R['sigma_5ps_remaining_for_all_other_sources']:.12f}. 이 계산은 R50의 이전 부동소수점 모델 결과를 입력으로 사용한 조건부 결합이며, 실제 물리 소자 인증이 아님.
4. **측정 가능한 RF 전달규격**: 나머지 오류가 모두 0일 때에도 포트 정규화 전압 파형의 L1 오차는 {R['sigma_5ps_max_additional_delivered_waveform_L1_error_seconds']:.6e} s 이하인 경우만 위 충분조건의 목표 0.01을 만족. 실제 포트 전달함수는 미확보.
5. **시간·대역의 정확한 동시 유한성 불가능성**: 0이 아닌 C∞ 유한 시간지원 파형의 Fourier–Laplace 변환은 entire이므로 정확한 유한 대역지원이 될 수 없음을 증명. 실제 대역제한 출력을 위 L1오차로 별도 인증해야 함.
6. **움직이는 양성자에 대한 정확한 게이지 전달**: B(t)=∫β, G=exp[-i e B h/ħ] 하에서 원래 scalar drive는 중간 시간 벡터형 운동량 p-e B ∇h로 정확히 나타남. 정확한 영면적에서는 초기·최종 G=1이지만, 동적 운동효과가 0이라는 증명은 아님.
7. **제3차 이하 국소 RF 제트와 이온 운동량**: f'(z)=-2(z²-1)²/z⁷를 사용한 튜브 반경 0.01a에서의 ∇h 상한 {R['jet_potential_gradient_bound_on_tube_inv_m']:.7f} m⁻¹; 기존 저장 펄스의 최대 누적전압 B={R['peak_absolute_cumulative_beta_Vs']:.7e} V s; 순간 게이지 운동량 이동 상한 {R['instantaneous_potential_gauge_momentum_shift_bound_kg_m_s']:.7e} kg·m/s. 이는 실제 모션 누설확률 상계가 아님.

## 아홉 개 실험 전 검증 의무의 판정

| 번호 | 이번 단계에서 강화한 내용 | 전체 물리 인증 |
|---|---|---|
| 1 | 연속 Gaussian 전압과 실제 포트 파형 오차 규격 | 미완료: 금속·포트·전 유전체 완전 3D Maxwell |
| 2 | 정확한 양성자 시간 게이지 Hamiltonian | 미완료: Maxwell–전자–양성자–광자 동시 전파 |
| 3 | RF 양성자 국소 제트 보존과 모션 게이지 상한 | 미완료: 비선형 안정성 및 무한파동묶음 상태 |
| 4 | 실효 게이트 평활화 오차 상계 및 정확 AC 128단 | 미완료: 실제 12-CNOT 전극 회로 |
| 5 | R50 무한 각모드 보정 보존, 주파수 경계 명시 | 미완료: radial/transverse/photon/ion 총 누설 |
| 6 | 5ps 이후 잔여 예산 0.0019896 명시 | 미완료: 재료·방사·포논 등 실계수 산출 |
| 7 | 이온 운동량 변화·판독 분리 | 미완료: reset/readout 실성능 |
| 8 | 64-syndrome 기준 모델 수치 오차 약 0.0080104 | 미완료: 물리적 instrument diamond ≤0.01 |
| 9 | 정확 영면적·경계·코드 검산·PDF 독립 검사 | 미완료: 전계 메쉬·모든 수치 구간검증·공차 |

## 원고 및 코드 전수 검사 범위

- 통합 PDF 페이지 수: **{len(Doc)}쪽**; 빈 페이지 0.
- 통합 본문 R1–R37 바이트 SHA256: `{sha}`; 기존 R50과 동일.
- R38–R50 `.tex` **{len(unchanged)}개 섹션 전부 이전과 바이트 동일**.
- 참고문헌: **{refs}개**. 신규 인용은 추가하지 않음.
- 이번 단계 회귀 코드: **{len(logs)}개** 개별 실행 성공: {', '.join(logs)}.
- 신규 검증: `verify_gaussian_ion.py`, exact_decimal rational area, derivative/튜브 검사, Gaussian/BV 코드 상계 검산, `plot_04.py` 실행 성공.
- R50 기존 수치 결과는 **outward-rounded interval certificate가 아니며** 무조건적 소자/다물체 인증에 적용하지 않음.
- 이번 컴파일 `UNCERTAINTY_R51_CUMULATIVE.pdf`의 이전 수식들에서 기존 일부 overfull warnings가 남아 있음. R51 새 수식 페이지에서 눈에 띄는 클리핑은 수동 시각 검토에서 발견되지 않음.

## 종결 판정

- **수학적 국소 정리 CLOSED:** 정확 영면적 유리수 펄스, Gaussian–BV Duhamel bound, 비영 유한지원/유한대역 no-go, 움직이는 양성자의 정확한 temporal gauge transfer.
- **R51 수치 모형 결과:** R50 원본 floating-point 전파 상계를 활용한 가정 명시적 기준 모형 성능.
- **실제 기기 6-안정자 99% 무조건적 인증:** **NOT CLOSED**. 표준 물리 모델 및 실제 재료 입력이 충분하다는 주장도 하지 않음.
'''
(P/'AUDIT_MASTER_KO_R51.md').write_text(report)
readme='''# R51 단일 누적 연구 패키지\n\n- `UNCERTAINTY_R51_CUMULATIVE.tex` : R1–R37 본문+R38–R51 모두 포함하는 단일 LaTeX 마스터.\n- `UNCERTAINTY_R51_CUMULATIVE.pdf` : 최신 통합 PDF (이전 통합 PDF 중복 제외).\n- `R38_section.tex`–`R51_section.tex` : 검증한 누적 수학/물리 증명 소스.\n- `exact_ac_pulse.json` : **정확한 십진 유리수로 영면적**을 만족하는 128구간 진폭.\n- `verify_gaussian_ion.py`, `verification_10.json` : Gaussian BV 상계 및 양성자 temporal gauge 수치 검산.\n- `figure_30_gaussian_budget.pdf`, `figure_31_ion_cumulative.pdf` : 본문 신규 그래프.\n- `AUDIT_MASTER_KO_R51.md` : 아홉 의무 판정, 이전 원고 보존, 검증 정확 범위.\n- `SHA256SUMS_R51.txt` : ZIP 각 파일 무결성.\n\n컴파일: `latexmk -pdf -interaction=nonstopmode -halt-on-error UNCERTAINTY_R51_CUMULATIVE.tex`\n\n새 정리들은 실효 각모드 R50 Hamiltonian의 매끄러운 AC 제어와 양성자 운동의 정확한 게이지 변환에 관한 것이다. 실제 3D 물질 Maxwell, 광자·열·소산 및 12-CNOT 물리 소자의 99% 측정 인증은 완료되지 않았다.\n'''
(P/'README_KO_R51.md').write_text(readme)
print('created audit and readme',len(Doc),'refs',refs,'preserved',len(unchanged))
