# V154 직접 Hamiltonian 열수송 — 대칭화된 2차 접선흐름의 증명 감사

**2026-10-31 (KST)** · **Han Jae Jun** · Chungnam National University

## 0. 판정 대상과 동일 모델 확인

- V153에 들어 있는 3차원 pinned nearest-neighbor quartic Hamiltonian을 바꾸지 않았다. 정확한 Gibbs 위치·Gaussian 운동량 측도, 실제 결정론적 Hamiltonian 시간발전, 주기 `T³` 및 원래 반사 이음매 `K×S¹`의 두 그래프를 유지한다.
- `Solid Torus`는 기존 위상적 filling 역할만 하며, 열소산과 시간혼합을 만드는 별도 Hamiltonian/마찰항으로 취급하지 않는다.
- V90, V91, V92, V96, V97, V101, V148 및 V153의 이전 정리 중 **클리핑 확률, 위치 Gibbs 공간 가중 Poisson 부등식, Fourier character/경계층 분해**는 이미 증명된 입력으로 명시했다. V154는 그중 시간발전 변분 노름을 실제로 다시 증명한 것이다.

## 1. V154.1: 2차 운동방정식 대칭화 (CLOSED, 대수적 증명)

클리핑된 실제 그래프의 선형화는 `qdot=p, pdot=-∇U_B(q)`이며 `K(t)=∇²U_B(q(t))`이다. 각 행에서 `Σ_y|K_xy(t)|≤Λ_B:=ν²+12L_B`, `L_B=Ω²+12g B_N²=O(log N)`.

`σ_B=√max(1,Λ_B)`, `S=diag(σ_B I,I)`로 놓으면 시간 의존 생성자 `SAS^{-1}=[[0,σ_B I],[-K/σ_B,0]]`의 격자별 행 블록 노름합은 `≤2σ_B`. 시간 순서 Dyson 전개는 각 블록의 이동이 인접 그래프에서만 가능함을 보존하므로

`Σ_y exp(a d(x,y)) ||[S DΦ_B^t S^{-1}]_{xy}|| ≤ exp(2σ_B exp(a)|t|)`.

이는 임의의 `K(t)` 변동을 허용하는 결정론적 연산자 부등식이다. `exp(O(t log N))`을 `exp(O(t √log N))`으로 개선하며, K의 고유벡터가 시간에 따라 같다는 가정이 없다.

## 2. V154.2–3: 실제 원본 동역학의 국소 및 경계 연결 (CLOSED, 기존 입력을 명시)

- V153의 `|t|≤N` 전체 원본 흐름과 클리핑 흐름 일치 사건을 재사용한다. V90에서 사용한 Gaussian IBP/나쁜 사건 Hölder 상계를 그대로 적용한다.
- 새 실제 두-전류 공간원뿔:

  `d_Y(a,b) ≥ K_h [log N + |t| √log N]`이면 `|E[j_b(0)j_a(t)]| ≤ C_h N^{-h}`.

- V91의 **기존 정적 Gibbs Poisson 지수** `exp(-c d/√log N)`은 손대지 않는다. 변분시간 성장 부분만 개선하여 두 원래 그래프의 공통좌표 비교 오차를

  `C_h N^{p_h}(1+|t|)(1+log N)^{p_h} exp(C_h|t|√log N - c_h d/√log N)+C_hN^{-h}`

  로 강화한다. 이는 시간상관 `C_g(t)`가 작아진다는 결론이 아니라 *서로 다른 그래프의 동일 물리적 국소 관측량에 대한 비교*이다.

## 3. V154.4: 거의 탄도시간 전체 상관함수 비교 (CLOSED_FROM_INHERITED_BOUNDS)

`R_N=N/(log N)^A`에서 **`A>1`**을 가정하면, 주기 격자의 seam 거리 `d~N`에 대해

`C R_N √log N - cN/√log N = C N/(log N)^{A-1/2} - cN/(log N)^{1/2} → -∞`

이며 절댓값은 어떤 고정 로그·다항식보다 빠르게 커진다. 공간원뿔 반경도 `o(N)`이므로 V92의 주기 격자 부피 telescope가 성립한다:

`sup_|t|≤R_N |C_{T,N}(t)-C_g(t)|=O_k(N^{-k})` (모든 고정 k>0).

반사 격자는 V148의 두-strip 분해를 이용한다. `ell_N=N/(log N)^r`, **`0<r<A-1`**이면 새 비교 지수에서 경계 차이가 무한히 강하게 억제되며 유일한 주된 비용은 strip 점유비 `ell_N/N`이다:

`sup_|t|≤R_N |C_{M,N}(t)-C_g(t)|=O((log N)^{-r})`.

이는 V153의 `A>3/2`, `r<A-3/2`를 강화한다. `R_N/N→0`이므로 확산시계 `N²`는 포함하지 않는다.

## 4. V154.5: 실물 Drude/Abel/Helfand 관측의 비교 (CLOSED, 값은 미결정)

- V151의 실제 궤도 제곱시간평균 양수증명과 V154.4를 결합하여 양쪽 격자에서 `mathscr D_{Y,N}(R_N)→D_g=ρ_g({0})`.
- `η_N=(log N)^B/N`일 때 정규화 Abel 필터 `η_N K_{Y,N}(η_N)→D_g`의 충분조건을 **`B>1`**로 개선한다.
- 주기 격자 비정규화 Abel 차이 `K_{T,N}(η_N)-K_g(η_N)→0`의 충분조건을 **`B>2`**로 개선한다.
- 주기 격자 Helfand rate는 같은 시간에 bulk rate와 차이가 사라진다. *그 rate 자체가 유한한 양의 값으로 수렴함은 입증하지 않는다.*

## 5. V154.6: 모든 4툴 Fourier 저파수 character 접촉 강화 (CLOSED_FROM_INHERITED_V96_V97)

V96/V97의 실제 plane character 및 Bernstein 부등식에 강화된 반경 `log N+t√log N`을 대입하면

`|A_m(η)-A_0(η)| ≤ C(m²/N²)[(log N)² + 2(log N)^{3/2}/η + 2(log N)/η²] + C N^{3-h} + 2M exp(-η N/(log N)^p)`, `p>1/2`.

`m_N≤N^δ`, `0≤δ<1`, `η_N=N^{-(1-δ)}(log N)^γ`에 대해 **`γ>1/2`**이면 차이가 0으로 수렴한다. 이전 V101의 충분한 로그 지수 `γ>1`을 강화한다. 그러나 실제 비영 character의 Ward 상계는 `η_N N/m_N→0`에서 비로소 작아진다. 새 비교가 충분한 경우 `η_N N/m_N≥(log N)^γ`여서 이 두 *충분 조건*이 여전히 충돌한다.

## 6. 원래 최종 목표에 대한 정확한 국소 인계

1. **Drude-zero (NOT CLOSED)**: V154의 궤도 제곱시간평균이 미지수 `D_g`에 수렴함은 증명했지만, 실제 원래 `g>0` 흐름에 대하여 `lim_{N→∞} mathscr D_{Y,N}(N/(log N)^A)=0`은 도출되지 않았다.
2. **엄격한 양의 유한 DC (NOT CLOSED)**: 원래 벌크 스펙트럼의 원점 선형질량 법칙 `ρ_g([-r,r])=2c_g r+o(r)`, `c_g>0`, 또는 동등한 실제 장시간 signed current cancellation이 확보되지 않았다. 적절한 spectral Abel/Helfand 등식은 값 자체를 결정하지 않는다.
3. **비선형 3D Fourier PDE (NOT CLOSED)**: 원래 비균일 local-Gibbs 초기조건의 evolved state에서, 시간 `N²` 및 공간 `N`에 대한 열류 block replacement 식 (V152)과 에너지장 집중을 증명하지 않았다. 정적 Gaussian convexity나 seam comparison으로 대체할 수 없다.

## 7. 기계 검사와 원문 보존

- `verify_v154.py`: **14,082/14,082** 검증. 양의 국소 Hessian 그래프, 비가환 시간별 Hessian, 접선행렬 노름, 지수 조건의 유한 표본 검사. 유한 검사는 분석적 정리를 대신하지 않으며 실제 고정 g 장시간 mixing의 검증도 아니다.
- `SOURCE_RETENTION_V154.json`: 원고의 `\\end{abstract}` 이후 기존 `V153_ADDITION.tex` 입력까지의 수학적 몸체 문자 전체를 이전 소스와 대조해 **완전 동일**로 확인. 기존 V120–V153 개별 추가 TeX 및 figures는 바이트 변경 없이 유지.
- LaTeX 재빌드 후 **445쪽** 통합 PDF. V153은 440쪽. LaTeX cross reference는 최종 빌드에서 미정의 없음.

**종결 범위**: 공간전파·계 간 비교·관측시계 개선은 CLOSED. 물리적 완전 열수송 3종 결론은 NOT CLOSED.
