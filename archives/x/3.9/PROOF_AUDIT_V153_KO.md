# V153 직접 Hamiltonian 열수송 — 거의 탄도시간 상관함수 전수 국소검증

2026-10-31 (KST) · Han Jae Jun · Chungnam National University

## 원본과 신규성 경계

- 원본 V152의 437쪽 누적 PDF 및 전체 LaTeX 소스, 기존 V120–V152 증명 부록 및 4툴 구조 유지.
- 원래 모델은 3D pinned quartic 순수 결정론적 Hamiltonian이며 T³와 반사 이음매 K×S¹에만 작용한다. Solid Torus filling은 진화법칙이 아니다.
- V101에 이미 존재하는 `N/(log N)^p` 물리적 **국소** light cone 연장은 신규 결과로 계산하지 않는다. V90 클리핑의 α=1 연장도 V101의 재사용이다.
- V153의 추가는 V92의 *원격 경계 동일화(local common-space)* 추정식과 V148 두-strip 경계를 V101의 거의 탄도시간 공간원뿔과 결합하여 **전체 벌크 상관함수**를 통제하는 것이다.

## 신규 정리 — 원래 Hamiltonian의 실제 Gibbs 상관함수

`R_N=N/(log N)^A`, `A>3/2`, `0<s<A−3/2`.

1. 원래 주기 T³: `sup_|t|≤R_N |C_{T,N}(t)-C_g(t)| ≤ C_{A,k} N^(-k)` (모든 고정 k>0).
2. 원래 반사 K×S¹: `sup_|t|≤R_N |C_{M,N}(t)-C_g(t)| ≤ C_{A,s} (log N)^(-s)`.
3. 두 물리 격자의 `R_N` 시간평균 열류 제곱의 무한부피 극한은 Drude atom `D_g=ρ_g({0})`이고, 실제 Drude 소멸 여부는 아직 모름.
4. `η_N=(log N)^B/N`: `B>3/2`이면 두 물리 격자에서 `η_N K_{Y,N}(η_N)→D_g`. 주기 격자는 `B>5/2`일 때 `K_{T,N}(η_N)-K_g(η_N)→0`. 후자는 물리적 DC 극한 값 자체를 결정하지 않는다.
5. 주기 격자의 실체 Helfand rate `B_{T,N}(R_N)`는 `B_g(R_N)`에 수렴하게 비교 가능하다. 양의 유한 한계의 존재는 미입증.

## 증명 접합부와 정확한 지수 조건

- 원래 V90의 *시간 t≤N 조건부 공간 거리*는 V101에서 이미 α=1 mesh로 검증됨.
- V92 공통공간 비교 실측 상계: `N^p (1+t)log N exp(C t log N - c d/sqrt(log N)) + O(N^-h)`; 클리핑의 높은 모멘트로 오차 제어.
- 주기: 경계 거리 d~N. 음의 지수 N/(log N)^1/2 이 양의 N/(log N)^(A−1)을 제압하는 조건은 정확히 A>3/2.
- 반사: 좁은 strip ℓ=N/(log N)^s. 음의 지수 N/(log N)^(s+1/2)가 양의 N/(log N)^(A−1)을 제압하는 조건 s<A−3/2.
- 원래 V148 양측 current strip의 restricted variance 비용 O(ℓ/N), 먼쌍 원뿔 비용 O(N^-h), 내부 비교 비용 super-polynomial.
- DC 무정규화 Abel tail의 1/η를 제압하려면 `η_N R_N=(log N)^(B−A)`의 지수가 1보다 커야 함. 따라서 B>5/2가 가능한 충분한 범위.

## 지역적 실패 / 미증명 인계

- V90/V92/V148의 이미 증명된 국소 공간 추정식을 가정 없이 독립적으로 처음부터 재구성했다는 주장은 하지 않는다; 명시된 정리와 증명식을 재사용한다.
- 시간상관 함수 자체가 0으로 붕괴한다는 부등식은 얻지 않았다. 정규화 Abel 한계는 `D_g`라는 미지수를 더 긴 시간에서 읽는 것뿐.
- 반사 격자의 logarithmic covariance error를 1/η로 나누면 오차가 커져 near-ballistic DC 비교를 만들 수 없다.
- N² 확산시계는 N/log^A N보다 훨씬 크다. 비평형 local-Gibbs block replacement, 양의 유한 벌크 Green–Kubo 적분, deterministic heat PDE는 모두 NOT CLOSED.

## 검산 로그

- `verify_v153.py`는 증명 지수의 정확한 기호 부등식과 추상적 양의 스펙트럼 Fejer 커널을 검산한다. **실제 비선형 장시간 dynamics 시뮬레이션/물리 상관감쇠 검산을 수행했다고 간주하면 안 된다.**
- 추가 LaTeX 부록은 V153 원문에 통합하고, 독립 PDF 및 전체 누적 PDF를 각각 빌드하여 페이지 수와 미정의 reference를 확인한다.
