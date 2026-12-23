# Direct Hamiltonian Thermal V176 — 증명 전수 감사

2026-11-06 (KST) · Han Jae Jun · Chungnam National University

## 1. 원래 물리 모형과 정리 입력

원고 (6)의 pinned nearest-neighbor quartic 3D Hamiltonian과 기존 주기 T³/반사 Möbius 그래프만 사용한다. 원래 Hamiltonian Gibbs 불변측도에서 정규화 전역 열류 `j_{Y,N}`를 사용한다. 입력은 V04/V05의 격자 크기 균일한 0·2차 **Liouvillian** 스펙트럼 모멘트, V72의 실제 전류 **확률변수** 4차 모멘트 `E j^4 <= mathfrak J_{4,g}^2`, V155/V156의 실제 유한체–벌크 비교, V173/V174의 wavelet 항등식, V175의 finite-clock Drude 복원식이다. 서로 다른 4차 모멘트(전류 변수 vs. Liouvillian spectral)를 혼동하지 않는다.

## 2. V176.1 — 유한시간 양의 Gram 행렬: CLOSED

`k_eta(t)=exp(-eta*t)-2exp(-2eta*t)` 및 `F_{r,R}(a)=∫_r^R eta exp(-a eta) d eta`를 정의했다. `F(a)`는 초등함수이고 `a=0`에서는 `(R²-r²)/2`이다. 실제 deterministic flow 시점값 `j_l=j(Phi^{lh}z)`를 대입하면

`Q^h(z) = 3h² ∑_{l,m} j_l K_{r,R}(lh,mh) j_m >= 0`

가 정확히 성립한다. Gram 행렬은 `K(s,t)=∫_r^R eta k_eta(s) k_eta(t) d eta`이므로 PSD가 무조건 성립한다. *조절자 적분은 정확히 제거*했고, Hamiltonian 시간발전을 수치 적분했을 때의 오차까지 제거한 것은 아니다.

## 3. V176.2 — 실제 흐름의 시간격자 편향: CLOSED

`||j||²<=m_*` 및 `||L_g j||²<=M_{2,*}`에서 `||d/dt [k_eta(t) U_t j]||_2 <= 5 eta sqrt(m_*)+sqrt(M_{2,*})`가 성립한다. 왼쪽 직사각형 시간격자 `h=S/L`에 대한 누적 L² 오차는 `(Sh/2)(5 eta sqrt(m_*)+sqrt(M_{2,*}))` 이하이다. V174에서 정확히 계산된 부호 있는 kernel의 L¹ norm `1/(2 eta)`를 결합해 PDF (V176.2)의 양의 다항식 오차항을 얻었다.

`N_n=n^4, S_n=n², r_n=1/n, R_n=n, h_n=n^{-6}, L_n=n^8`이면

`|E Q^h_{Y,n} - Q_{Y,n}| <= C_{g,T,nu,Omega}/n²`,
`C=9m_*+4sqrt(m_*M_{2,*})+M_{2,*}`.

모든 그래프 크기에서 동일한 상수를 사용한다. 이는 **실제 시간 적분의 L² 평균 편향**이지 해밀토니안 ODE 계산의 유한 정밀도 오차 상계는 아니다.

## 4. V176.3 — 표본 측정의 통계 오차: CLOSED

동일한 한 궤도 내 시점들 사이의 독립성은 요구하지 않는다. 단지 외부 컴퓨터 실험에서 매 회차 **Gibbs 초기조건**을 독립적으로 추출한다. V72의 `E j^4 <= mathfrak J_{4,g}²`와 Gibbs 불변성을 사용한다. 부호 kernel의 변동량 `Var(|k_eta|)=5/4`를 이용하면 `h∑|k_eta(lh)|<=1/eta`이고 따라서 `||Q^h||_2 <= 6 mathfrak J_{4,g} log n`이다.

독립 초기 상태 `M`개의 표본평균 `Dhat`에 대해, 확률 `1-delta` 이상으로

`|Dhat-D_g| <= b_{Y,n} + C/(n² log2) + mathfrak J_{4,g}(1+6 log n/log2)/sqrt(M delta)`.

여기서 `b_{Y,n}`은 **V175의 실제 벌크·IR 편향**으로 `I_{g,n}=∫_0^{1/n}W_g(eta)d eta`를 포함한다. `I_{g,n}->0`은 기존 증명이지만 그 상계를 계산하는 원래 모델의 정량적 식은 아직 확보되지 않았다. 그러므로 이 확률식은 수학적으로 참이지만 **실제 유한 n에서 수치 계산만으로 D_g의 구간을 출력할 수 있는 완결된 confidence certificate는 아니다**.

## 5. V176.4 — 극한 Drude 값의 거의 확실한 복원: CLOSED

`M_n=n^6, delta_n=n^{-2}`라 두면 표본오차 `O(log n/n²)`, 격자시간 적분 오차 `O(n^{-2})`, V175 `b_{Y,n}->0`이 분리되어 성립한다. `∑ delta_n<∞`이고 첫 번째 Borel–Cantelli 정리로

`Dhat^h_{Y,n,n^6} -> D_g`, almost surely.

이는 **모든 n**의 정확한 Gibbs 표본·정확한 원래 Hamiltonian orbit evaluations를 규정한 수학적 정리이다. Gibbs 표본 생성 시간과 ODE 부동소수점 오류를 포함하는 끝단 간 다항시간 알고리즘을 확보한 것은 아니다. 극한의 *값*은 어떤 경우에도 0으로 가정하지 않았다.

## 6. 직접 검산 및 문서 보존

`verify_v176.py`가 독립 계산 457건을 통과했다: regulator elementary integral 120, positivity/Gram integral 255, spectral clock-mesh bound 80, zero-frequency atom 0.23이 있는 양의 스펙트럼 toy example 2. 마지막 toy는 원래 quartic 모형이 아니며 **반례·양의 D 유지 가능성을 검출하기 위한 수치 점검**이다. 수치 검산은 무한시간 산란 또는 `D_g=0` 증명을 대체하지 않는다.

V176 누적 논문 499쪽, V176 부록 3쪽. V175 496쪽 중 487쪽 텍스트 완전 일치. 표지 1쪽과 목차/참조 15~22쪽의 문자만 갱신되었다. 신규 페이지 497~499를 렌더링해 본문 잘림을 수정하고 재검증했다. CRC/SHA-256, 독립 ZIP 빌드 검증은 별도 패키지 로그 참조.

## 7. 정확한 종결 상태

- **CLOSED:** V176.1–V176.4 (기존의 V04/V05/V72/V155/V156/V173–V175 정리를 명시적 전제로 함).
- **NOT CLOSED:** 원래 `g>0` 모형의 `D_g=0` — 극한을 계산하는 *방법*과 극한의 *값*은 구별해야 한다.
- **NOT CLOSED:** `lim_{eta->0} W_g(eta)`가 양의 유한 상수라는 장시간 동역학.
- **NOT CLOSED:** 비균일 Gibbs 초기자료의 시간 `N²`에서 국소 열류를 비선형 Fourier 법칙으로 치환하는 정리.
- **NOT CLOSED (numerical handoff):** 원래 Gibbs 초기조건의 **인증된 독립 표본**과 해밀토니안 ODE에 대한 **전체 시간간격 인증 오차**. 새 theorem은 이를 전제로 한 정확 오라클의 시행 횟수를 보였을 뿐이다.
