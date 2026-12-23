# Direct Hamiltonian Thermal V187 - 국소 증명 감사

**2026-11-17 (KST)** — Han Jae Jun · Chungnam National University

## 원래 물리계 및 변화 없음

- 원래 3차원 pinned quartic Hamiltonian, Gibbs 분포, 진정한 비선형 Liouville 흐름, 원래 정규화 종방향 전류 `j` 및 V186의 bond-potential 게이지 `b` 유지.
- 두 원래 그래프 `T^3`와 site-centered reflected Möbius 그래프 유지. 새 산란율·확률잡음·새 결합 없음.
- 신규성 범위: V08의 고정 유한격자 DC 게이지 동치와 V186의 조건부/정규화 Abel 비교를 사용하되, *반사 대칭성에 의한 전주파수 직교*와 *격자균일 비정규화 Abel 오차*를 새로 증명.

## V187.1 — 양쪽 그래프의 물리적 longitudinal reversal: CLOSED

정확한 격자 작용 `R(i,a,c)=(N-1-i,a,c)`를 사용. 반사 접합 S(N−1,a,c)=(0,−a,c) 포함 `R S R = S^{-1}`. 세 방향 모든 무향 nearest-neighbor bond 보존, H∘R=H, Gibbs·symplectic·Koopman 보존. `Rj=-j`, `Rb=b`, `R Lb=Lb`.

## V187.2 — 모든 시간 및 모든 주파수의 열류-게이지 직교: CLOSED

반사 홀짝 Hilbert 공간이 각각 정확한 flow와 Borel 스펙트럼 투영에 불변이므로 다음 항등식은 모든 t, Borel 집합 E에서 성립:

`<U_t j,Lb>=0`, `<P_E j,P_E Lb>=0`.

정확한 양의 스펙트럼 분해:

`dρ_{j+θLb}=dρ_j+θ² ω² dρ_b`.

영주파수 창 차이는 `0≤ρ_{jθ}([-r,r])-ρ_j([-r,r])≤θ²r²b_*²`, N 및 그래프에 균일.

## V187.3 — 실제 비정규화 Abel 동치의 조건 제거: CLOSED

모든 r>0,

`K_θ(r)-K_0(r)=θ²r (||b||²-rK_b(r))`,

따라서 `0≤K_θ(r)-K_0(r)≤θ²rb_*²`.

이전 V186.3에서는 D_g=0을 전제했으나, 이 *게이지 동치*는 이제 해당 전제 없이 성립. 이는 DC **값의 존재**를 증명하는 정리가 아니다.

정확한 finite-clock Helfand 분해:

`||X_t^θ||²=||X_t||²+θ²||U_t b-b||²`,

따라서 normalized 차이는 `≤4θ²b_*²/t²`. V186의 `O(1/t)`보다 강화.

## 독립 수치·대수 검산

- `verify_v187.py`: N=3,...,8 두 원래 그래프에서 permutation S/R, 세 방향 edge 집합 보존, 전체 H와 Hamiltonian vector-field equivariance, 현재 j/b/Lb parity 검사. N=3,4 실제 비선형 유한시간 ODE 흐름 대칭 검사.
- 독립 parity-preserving finite skew-adjoint generator에서 스펙트럼 측도, Abel 커널, Helfand 분산의 정확한 항등식 확인.
- `V187_VERIFICATION.json`의 테스트 통계에 따라 PASS. 이 수치검사는 영시간 저주파 소산, 열역학적 극한, 불변 열류 Drude 소멸의 증명으로 사용하지 않음.

## 국소 failure ledger

- **CLOSED:** 두 실제 그래프의 R 반사와 전체 흐름의 교환.
- **CLOSED:** 전시간 직교, 전주파수 스펙트럼 가법성.
- **CLOSED:** 격자균일 Abel `O(r)` 동치(추가 D=0 가정 불필요).
- **CLOSED:** Helfand 게이지 차이 `O(t^{-2})`.
- **NOT CLOSED:** 실제 벌크 잔여 반사-홀 열류의 `D_g=0`.
- **NOT CLOSED:** `0<lim_{r↓0} K_g(r)<∞`.
- **NOT CLOSED:** 비균일 초기상태에서 `N²` 비선형 Fourier current replacement.

정확한 종결 연결은 반사-홀 **불변** 부분공간에서 `P_{ker L_g}j_g=0`임을 실제 무한체 동역학에 대해 증명하는 것이다. 현재 증명된 것은 반사-짝 게이지 분해이며, 이 미해결 연결을 전제로 사용하지 않았음.
