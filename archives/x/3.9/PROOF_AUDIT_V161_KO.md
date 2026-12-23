# V161 독립 국소 증명 감사 — 원래 Hamiltonian의 인과적 유한시간 열류 필터

- 기준: 2026-11-01 (KST)
- 저자: Han Jae Jun (Chungnam National University)
- 누적: V160 461쪽 + V161 신규 3쪽 = 464쪽
- 보존된 원형: 3차원 pinned nearest-neighbour quartic Hamiltonian, 정준 Gibbs 상태, 실제 Hamiltonian Koopman 흐름, 물리적 winding 열류, 원래 T³ 및 반사/Möbius 격자.

## V161.1 — 실제 궤도의 유한시간 양의 스펙트럼 필터: CLOSED

명시적 짝수 정규화 C∞ bump φ(t)를 길이 R의 **전방 시간** [0,R]에 적용한다.

`Xi_YN(R)=E | ∫_0^R dt φ(t/R-1/2) j(Φ^t)/R |²`

스펙트럼 정리에 따라 정확히 `∫ |hat_phi(R*ω)|² dρ_YN(ω)`이다. 시간 가중치가 비음수이고 적분이 1이므로 `0≤Xi≤m_YN`이고, 시간차 |t−s|≤R에서 이미 증명된 상관함수 비교의 sup 오차가 그대로 Xi 비교의 절대 오차가 된다. 별도의 시간혼합이나 산란 가정 없음.

## V161.2 — 실제 주기 격자 near-ballistic 연결: CLOSED_FROM_V155

V155.3(정확도 k=4)의 기존 전제 `sup_{|t|≤τ₄N/logN}|C_TN(t)−C_g(t)|≤C₄ N⁻⁴`를 그대로 적용한다. 따라서 시간 `R_N=τ₄N/logN`에서 `|Xi_TN(R_N)−Xi_g(R_N)|≤C₄N⁻⁴`. V160의 반사 이음매 격자에 **이 추정률을 임의로 확대 적용하지 않는다**.

주파수창 `M_g(b/R_N)=ρ_g([-b/R_N,b/R_N])`에 대해:

- 임의 b>0, 정수 r≥1:
  `max(0,Xi_TN−ε_N−M_r²m_g/b^(2r))≤M_g(b/R_N)`.
- 0<b<π:
  `M_g(b/R_N)≤(Xi_TN+ε_N)/cos²(b/2)`.
- 원점 원자 `D_g≤Xi_TN+ε_N`; `Xi_TN(R_N)→D_g`.

이는 모두 양의 필터의 점별 부등식, 반복 부분적분, dominated convergence에서 나온 결과다. 주파수 창 상·하계의 허용 b 구간을 혼동하지 않는다. 미지인 Drude 값의 소멸은 아직 아님.

## V161.3 — 양의 사차 결합에서 원형 장시간 관측 열류의 엄밀 억제: CLOSED_FROM_V05

기존 V05의 원래 Liouvillian 고주파 질량 하한을 **중복 신규 정리로 선언하지 않는다**. 정확한 상수 `b5=54g²T⁴/H_g²`, `omega*=sqrt(b5/(2 D_04))`, `d*=b5²/(4 mathscr_C_8)`을 재사용한다. 모두 g>0에서 엄격히 양수이며 N 및 두 격자와 독립이다.

`m_YN−Xi_YN(R)≥d*[1−min(1,M_r²/(R omega*)^(2r))]`.

이 정리는 실제 물리적 시간 평균 분산에 대한 **새로운 유한시간 귀결**이며, R_N→∞이면 양쪽 원래 그래프 모두 liminf 손실 ≥ d*>0이다. 0 아닌 주파수 질량이 존재한다는 V05 자체는 원래 결과이다. 열류 전체가 혼합하여 0으로 수렴한다는 명제는 포함하지 않는다.

## V161.4 — 유한 DC 극한이 참일 때의 물리적 계측값 보정: CLOSED_ONE_WAY

**추가 전제** `K_g(η)→L∈[0,∞)` 아래만:

`lim_N R_N Xi_TN(R_N)/(2∫ φ²)=L`.

L>0은 원래 V24 양의 측도 Tauber 정리 `M_g(r)/r→2L/π`, 재척도된 스펙트럼 측도의 vague convergence, 빠른 Fourier 꼬리와 Plancherel에서 나온다. L=0에서는 `R Xi_g≤Sφ K_g(1/R)→0`으로 별도 확인한다. 물리 격자 전달 오차에 시간 R_N을 곱해도 `O(N⁻³/logN)→0`. 임의 smooth bump에 대한 역방향 필요충분 동치는 이 증명에서 주장하지 않는다.

## 독립 자동 검산과 형식

`verify_v161.py`에서 8개 검산 범주 모두 PASS. 구체적으로 정규화, 1·2차 미분을 이용한 부분적분 부등식, 작은 원점창의 cosine 하한, 실제 Drude 원자 포함 예제, 스펙트럼 구간의 양쪽 상계, 양의 임의 원자 측도 2,000개에서 고주파 손실, 연속 Gaussian 스펙트럼의 DC Plancherel 계수, 정규화 시간창의 covariance 전달계수를 확인. 이는 수치 예시이지 보편 정리의 증명이 아니다.

LaTeX 두 차례 성공적으로 컴파일: 464쪽. 신규 462–464쪽 렌더링 확인. 이전 V160 PDF 66–461쪽의 추출 텍스트 페이지별 일치; 기존 누적 TeX의 변동은 버전/초록/신규 input만이다.

## 최종 국소 판정

- **CLOSED:** V161.1의 보편 스펙트럼 항등식, V161.2의 점별 창 질량 부등식, V161.4의 명시적 조건하 한 방향 보정.
- **CLOSED_FROM_V155/V05:** V161.2의 원래 주기 near-ballistic 비교와 V161.3의 실제 Hamiltonian 분산 억제.
- **NOT CLOSED:** 실제 고정 g>0에서 Xi_N(R_N)→0, D_g=0, 0<K_g(0+)<∞의 무조건적 증명, 비평형 N² 시간의 3차원 비선형 Fourier 법칙.
