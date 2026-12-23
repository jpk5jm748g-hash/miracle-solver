# Quantum PCP R02–R62: 최종 미해결 연결 감사

2026-11-24 KST. 기준: R62 누적 PDF 281쪽, 원본 LaTeX 및 115파일 ZIP. 연구 버전 증가는 중단한다.

## 감사 범위와 재현 결과
- 누적 원고의 전체 장 구조, 포함된 R46–R62 증명 장부, R10 보존본, 주요 최종 명제의 수식·가정·정규화·구성 알고리즘 연결을 조사했다. 모든 역사적 보조정리의 독립 재증명을 완료했다는 의미는 아니다.
- ZIP CRC PASS; 내부 SHA-256 114개 일치. ZIP SHA-256: `552efc39b347e444c541d03b053698e93d59eb524c4a571402bc8848a4bed257`.
- 확장된 LaTeX: 장 59개, 라벨 970개(중복 0), theorem 116개, lemma 27개, proposition 48개, corollary 64개, proof 환경 251개. R10 원본 70쪽의 추출 텍스트가 누적본 마지막 70쪽과 모두 일치.
- R62 검증 코드 독립 재실행: 전체 물리 행렬 4건, 정확 유리수 LDL 5건, 보간 검사 600건 PASS. 수치 검사는 전칭 증명을 대신하지 않는다.

## 누적 장별 연결 감사 (PDF 실제 페이지 번호)

| 구간 | 페이지 | 현재 확보된 범위 | 최종 명제와 연결할 때 미해결인 부분 |
|---|---:|---|---|
| R02–R10 보존본 | 212–281 | torus stabilizer, holonomy, syndrome, Gaussian 필터, 기하학적 모델의 에너지 및 직접 국소성 분석 | 조합론적 위반수에서 전칭적 양자 에너지 밀도로의 전달 |
| R11–R12 | 13–23 | 전역 다항 필터, 클록 지지집합 밀도, encoded OR | 고정 국소성 구현과 전체 상태 soundness 동시 달성 |
| R13–R24 | 23–74 | 지정된 앵커·매칭·코드·섭동·twirling·Feshbach·저에너지 모델 | 임의 QMA 입력에서 상수 상대 간극을 생성하는 연결 |
| R25 | 75–78 | 명시적 기하학적 보호: E_out=E_geom+E_in, NP-hard 상수 간극 하위계열 | 일반 QMA 입력의 간극 증폭; R25 자체는 원래 간극을 보존할 뿐 |
| R26–R30 | 79–96 | tensor-OR, recentering, incidence, macro-test sparsification | 증가하는 tensor locality를 정규화 간극 손실 없이 분해 |
| R31–R36 | 97–112 | 코드 공간/전체 공간 구별, 국소 구별가능성, 보조계 복구 | 일반 입력의 국소적 위반 검출/복호화 |
| R37–R40 | 113–127 | 명시적 OR-tree, 결정론적 유한체 샘플링, QMA source normalization | r 증가와 함께 감소하는 상대 간극 제거 |
| R41 | 128–132 | QMA-hard 상수 간극 macro-test; 별도의 고정 국소 NP-hard 계열 | 두 속성을 일반 QMA 입력에서 동시에 성립시킴 |
| R42 | 133–136 | Gaussian/Chebyshev 전역 필터: YES <=1/4, NO >=3/4 | F_x의 고정 국소성 및 전체 상태 구현 |
| R43 | 137–139 | QG-1~4가 성립하면 3/16 간극이라는 조건부 정리 | QG-2, QG-3, QG-4 전체 |
| R44–R50 | 140–168 | decoder block, 특수 국소 양자 인증, 알려진 groundspace/Clifford/flag, 코드 보완 | 일반 QMA 입력에 대해 특수 구조를 생성하는 균일한 방법 |
| R51–R54 | 169–185 | hypergraph/LP/SDP 및 정확한 쌍대식 | 임의 입력에 대해 동시 SDP 실현 가능한 (V,D,K)의 직접 다항시간 구성 |
| R55–R59 | 186–199 | 인증 혼합의 동일 가중치/결정론적/유리수/Gaussian 국소 변환 | 최초의 인증 혼합 자체 생성; 국소 Gaussian 효과 평균은 전역 Gaussian 필터가 아님 |
| R60–R62 | 200–210 | 임의 QMA의 양의 5-국소 회로 해밀토니안, 역다항 간극, 전체 상태 하한 | 상수 에너지 밀도 간극; 단위 가중치 unary clock의 NO 에너지는 정확한 차수 T^-2 (정규화 전) |

## 핵심 잔여 정리: R43의 QG-2/3/4

R43 Definition 40.1, Theorem 40.2, eqs. (383)–(390).

1. QG-2: 단일 결정론적 다항시간 알고리즘으로 모든 QMA source x를 고정 k*, polynomial N_x,M_x, polynomial-bit positive contractions g_{x,j}, polynomial-size V_x,D_x에 매핑. D_x(V_x sigma V_x^*)=sigma를 모든 sigma에 대해 증명. V,D를 제공받는 SDP와 구분한다.
2. QG-3: 모든 물리 상태에 대해 K_x/M_x >= 3I/32 + D_x^*(F_x)/2. 코드 공간 밖·불법 ancilla·얽힘 상태까지 포함. NO 에너지 밀도 >=15/32를 산출해야 한다.
3. QG-4: 동일 출력 K_x 및 동일 V_x에서 V_x^* (K_x/M_x) V_x <=5I/32+F_x/2. 모든 source 상태에 대한 encoded upper bound; YES 에너지 <=9/32.

이 셋은 각각 독립된 알고리즘을 모아놓는 것이 아니라, 동일한 출력에 대해 동시에 성립해야 한다. QG-1은 R42에 의해 확보되어 있다. QG-2~4가 확보되면 3/16의 normalized promise가 바로 따라온다. 일반 Quantum PCP 자체에는 정확한 decoder나 전 상태 encoded completeness보다 약한 조건이면 충분하다. 단일 uniform reduction에서 고정 k, polynomial resources 및 모든 NO 상태의 bM 하한, 적어도 하나의 YES witness의 aM 상한, 상수 b-a>0을 증명하는 것이 최소 종료 기준이다.

## 정확한 연결 보정과 과잉 목표 제거

- R62 eq. (607)은 A/B=1/2. R42/R43 eq. (383)은 A/B<=1/32. 그대로 대입할 수 없다. 기존 R40 source normalization은 이미 이 비율을 제공한다. R62를 직접 쓰려면 qYES<=1/(1024T)로 표준 증폭하고 B0=1/[16T(T+1)]를 두면 A<=B0/64이다. M개의 각 항을 eta=B0/(256M) 정밀도로 R58 방식으로 복구하면 절대 해밀토니안 오차 <=2M eta=B0/128. A'=3B0/128, B'=127B0/128로 잡아 A'/B'=3/127<1/32. 이는 기존 증명으로 해결 가능한 입력 연결이지 별도의 난제가 아니다.
- R54의 SDP feasibility t_*>=0이면 R43의 수학적 인증에는 충분하다. R55 이후의 delta>0은 보존 마진을 위한 충분조건이다. 일반 QPCP에 별도 양의 delta가 필수인 것은 아니다. K의 명시적 convex decomposition을 다항시간에 얻은 뒤 정규화 연산자 노름 오차 <=1/32로 변환하면 (정확한 9/32,15/32 대신) YES<=10/32, NO>=14/32, 간극>=1/8이 성립한다. 단, 이를 위해서는 최초 local decomposition이 균일하게 주어져야 한다.
- R62 Lemma 59.2의 임의 사영연산자에 대한 증명 중 norm=1 표기는 zero projector의 경우 norm<=1로 읽어야 한다. 실제 부등식은 <=1만 사용하므로 결론에는 영향 없음.
- R60/R61 과거 finite scripts의 초기화 합/union-projector 차이는 R62 Remark 59.7에서 명시되고 R62 실제 합으로 검산 완료. 과거 스크립트는 역사적 자료로만 사용해야 한다.
- R62 Remark 59.8: 실제 근접 이웃 기하학 시뮬레이션과 단순 위치 라벨/순열 공변성은 다르다. 고정 k-local Quantum PCP의 필수 종료 조건은 근접 이웃 시뮬레이션이 아니다. 별도 물리적 근접 이웃 주장을 하고자 하는 경우에만 추가 증명 필요. R37에서 복제 source 전체 bounded degree도 미확립이나 기본 목표에는 추가 조건이다.

## 중단 규칙

추가적인 unary-clock 상수 개선, Gaussian Taylor 차수 개선, SDP 정밀도 개선, rounding 및 소규모 사례 반복은 중단. 기존 R62 단위 가중치 클록의 정확한 차수 한계 및 기존 R37–R40 OR-tree 정규화 손실을 그대로 재사용하는 대신, 새로운 직접 국소 검사 구조가 동일한 QMA 입력에 대해 상수 상대 간극을 달성하는 양쪽 부등식을 목표로 한다. 이 감사는 R63 연구 버전을 만들지 않으며 R62의 수식/원본은 변경하지 않는다.

## 종료 판정
- R42 전역 필터, R62 QMA 역다항 source, R54 쌍대 정리, R55–R59 supplied-mixture serialization: 문서에 명시된 범위에서 CLOSED.
- QG-2/3/4의 일반 QMA 입력에 대한 동시 달성: NOT CLOSED.
- 일반 Quantum PCP: NOT CLOSED.
