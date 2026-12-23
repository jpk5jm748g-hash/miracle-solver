# V155 원래 결정론적 Hamiltonian 열수송 — 신규 증명의 국소검증

**2026-10-31 KST** · **Han Jae Jun (Chungnam National University)**

## 1. 동일한 미시 모델과 기존 증명 구분

- 원래의 3차원 pinned nearest-neighbor quartic Hamiltonian, 정준 Gibbs 측도, 실제 longitudinal winding current, 주기 `T³`와 원래 반사 이음매 `K×S¹`의 두 격자를 전혀 변경하지 않았다.
- V154의 `O(sqrt(log N))` 시간변분 성장률, `exp[-c*d/sqrt(log N)]` 공통공간 Gibbs 이음매 비교, 국소 현재공간 원뿔, V148 두-strip 부등식, V92의 전체 열류 covariance 텔레스코프를 기존 입력으로 사용했다. 신규 핵심은 고정 거듭제곱 로그보다 **빠르게 임계에 접근하는 관측시간과 임계상수 관측시간**을 엄밀하게 조합한 것이다.
- 공간 비교는 시간상관함수의 크기나 소멸을 제어하지 않는다. 이를 최종 Drude 소멸 정리로 바꾸지 않았다.

## 2. V155.1: 임계 로그 시간 지수 — CLOSED (V154의 정확한 재조합)

기존 공통공간 비교의 비다항 인자 지수는

`C_h*t*sqrt(log N) - c_h*d/sqrt(log N)`.

고정 거리 `d≥a*N`에 대해 `t=N/[log N*u_N]`, `u_N→∞`로 놓으면

`(N/sqrt(log N))*(C_h/u_N-a*c_h) ≤ -a*c_h*N/(2*sqrt(log N))`

가 결국 성립한다. 모든 고정 정밀도 `h`에 대해 참이며 다항 선행계수를 제압한다. 또한 원하는 정밀도 `k` 하나를 고정하면 `tau_k<a*c_h/(2*C_h)`인 **양의 고정 상수**로 `t=tau_k*N/log N`도 허용된다. 이 경우에도 전파원뿔 `O(log N+N/sqrt(log N))=o(N)`이므로 먼쌍 제어는 독립적으로 통과한다.

## 3. V155.2: 양쪽 원래 격자의 near-critical covariance — CLOSED_FROM_V154

`L_N=log N`, `u_N→∞`, `u_N=o(N/L_N)`, `R_N=N/(L_N*u_N)`가 결국 증가하는 경우:

- 주기 격자 `sup_|t|≤R_N |C_(T,N)(t)-C_g(t)| = O_k(N^(-k))` for every fixed `k>0`.
- 반사 격자 `ell_N=ceil(N/sqrt(u_N))`를 쓰면 boundary cost `O(ell_N/N)=O(u_N^(-1/2))`.
- 반사 격자의 내부 이음매 지수는 `(N/sqrt(L_N))*(C_h/u_N-c_h/(2sqrt(u_N))) ≤ -c_h*N/(8sqrt(u_N*L_N))`이고, `u_N*L_N=o(N)`이므로 모든 다항 계수를 제압한다.
- 원래 국소 전파 원뿔과 strip 폭의 비는 `O(L_N*sqrt(u_N)/N + 1/sqrt(u_N*L_N))→0`이다.

명시적 `u_N=loglog(N+e^e)`를 대입하면 `R_N=N/[log N loglog(N+e^e)]`이며 이전 고정 `A>1`의 `N/(log N)^A`보다 길다.

## 4. V155.3: 주기 격자 상수배 임계시계 — CLOSED_FROM_V154

각 `k`에 대해 작은 고정 `tau_k>0`를 택해

`sup_|t|≤tau_k*N/log N |C_(T,N)(t)-C_g(t)|=O_k(N^-k)`.

`tau_k`는 정밀도에 의존할 수 있으므로 **모든 k에 공통인 tau를 주장하지 않는다.** 텔레스코프 상한의 크기 의존성과 원래 상관함수 원뿔 조건을 확인했다.

## 5. V155.4: 임계 Abel 필터 — CLOSED_FROM_V154

- 위 growing window에서 양의 squared-time-average는 두 격자 모두 기존의 **미지수** `D_g=rho_g({0})`로 수렴한다.
- `lambda_N→∞`, `lambda_N=o(N/log N)`이며 필요한 단조성이 있으면 `eta_N=lambda_N*log N/N`에 대해 `eta_N*K_(Y,N)(eta_N)→D_g`가 주기 및 반사 격자에서 모두 성립한다. 특히 `eta_N=log N*loglog(N+e^e)/N`까지 개선한다. `u_N=sqrt(lambda_N)`의 반사 오차는 `O(lambda_N^-1/4)`이고 꼬리필터는 `exp(-sqrt(lambda_N))`다.
- 주기 격자는 `tau_4`를 택한 뒤 `b_g=2/tau_4`를 정의하면 `eta_N=b_g(log N)^2/N`, `eta_NR_N=2log N`, 따라서
  `|K_(T,N)(eta_N)-K_g(eta_N)|≤[C_4*N^-4 + 2c_+(g)N^-2]/eta_N=O(1/[N(log N)^2])→0`.
- 이는 V154의 충분조건 `B>2`에서 로그 **임계지수 `B=2`의 계수형 종료**를 얻은 것. 물리적 `K_g(eta)`의 실제 값/유한 DC 존재를 증명한 것으로 혼동하지 않는다.

## 6. Drude zero 연결의 정확한 실패 — NOT CLOSED

새로운 주기 임계관측 결과는 다음의 정확한 동치만 제공한다:

`D_g=0 iff lim_(N→∞) E[ |(log N)/(tau_*N)∫_0^(tau_*N/log N) j_(T,N,g)(Phi^t z)dt|² ]=0`.

**실패 위치**: 새 공간 비교는 왼쪽과 오른쪽이 같다는 사실을 증명하지만, 오른쪽의 한계를 0으로 만드는 시간상관 소산 부등식은 증명하지 않는다. 이 부분에서 소산을 외부 조건으로 가정하거나 조화 모델의 에너지 포논 산란을 맹목적으로 적용하지 않았다.

`g=0`에서 같은 strictly convex Gibbs 및 공간전파 상계가 성립하지만 `J_0=-(Omega²/2)p^T D_1 q`는 정확한 보존량이고, `D_0=Omega^4 T^2/(2pi)^3 ∫ sin² k1 / [nu²+4Omega² ∑sin²(kj/2)]d³k>0`. 따라서 V154–V155가 사용하는 공간·정적 부등식만으로 `D_g=0`이라고 결론내리는 추론은 수학적으로 성립하지 않는다. **이는 g>0 모델에 대한 반례가 아니다.**

별개의 정확한 미완료 접점: 양의 유한 DC를 얻으려면 실제 `rho_g`의 원점 밀도/태버형 점근이 필요하며, 비상수 온도장의 3D Fourier PDE에는 시간 `N²`에 대한 비평형 current block replacement가 필요하다.

## 7. 독립 계산·보존·편집 검증

- `verify_v155.py`는 V155 지수 조건의 유한 대입과 조화 격자의 실공간 대칭행렬 추적 대 Fourier 합 공식(3³,4³,5³)에 대한 독립 계산을 실행한다. V155_VERIFICATION.json의 계산 결과는 `~1e-16` 이내 일치한다. 이 계산은 위의 분석적 증명을 대체하지 않으며, 실제 g>0 장시간 열혼합을 시뮬레이션하거나 입증하지 않는다.
- V154 통합 TeX의 수학적 원문 섹션은 그대로 보존하고, 맨 앞 abstract의 V155 요약과 새 부록 입력만 추가했다. 기존 V120–V154 TeX 및 원래 검산코드/도면은 바이트 단위로 보존한다.
- LaTeX 3회 빌드 후 총 **448쪽**, 미정의 참조 없음. 마지막 증명 페이지를 실제 PNG로 렌더링해 검사했다.

**최종 판정**: 임계 로그 관측시간과 Abel 비교 CLOSED. 고정 g>0 완전 Drude 소멸, 엄격한 양의 유한 DC, 비평형 N² Fourier 법칙 NOT CLOSED.
