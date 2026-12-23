# V178 증명 감사 보고서 — Direct Hamiltonian Thermal

기준: 2026-11-06 (KST). 논문 본문 503–504쪽의 신규 수식 (1850)–(1857)을 대상으로 한다.

## 원래 모형

원래 3차원 pinned quartic Hamiltonian (eq:H), 원래 Gibbs 분포, 원래 longitudinal 에너지 열류, 원래 주기 및 반사 격자를 유지한다. 기호 V=N^3, U(q)=nu² |q|²/2 + Σ_b[Omega²(delta_b q)²/2+g(delta_b q)⁴/4], L=p·∇q−∇U·∇p, g>0. μ=μq ⊗ N(0,TI_V). 열류 j=p·a(q)이고 p에 대해 1차 Hermite chaos이다.

## 신규 정리별 전수 검증

1. **V178.1 CLOSED — 분포 의미의 0차 방정식.** 임의의 운동량-홀수 L² 불변함수 F에 대해, φ(q)를 Koopman generator 시험함수로 취하면 T div b − ∇U·b=0. F, b의 사전 매끄러움을 요구하지 않는다.
2. **V178.1 CLOSED — 분포 의미의 2차 방정식.** 시험함수 φ(q):p_i p_j:의 실제 Liouville 미분과 Gaussian Wick 수축을 이용해 ∂_i b_j + ∂_j b_i + T∂_k c_kij − U_k c_kij=0. 홀수 Hermite 차수 5 이상은 해당 시험함수와 직교한다. 17건의 독립 기호검산에 5차 chaos 시범항을 포함했다.
3. **V178.2 CLOSED — 일반 L² 불변량의 3차 chaos 필수성.** c=0이면 약한 Euclidean Killing 방정식에 의해 b=d+Aq, A skew. Weighted divergence 식에 삽입하여 pinning이 d를 제거하고 기존 V68 quartic skew-rigidity가 A를 제거한다. 그러므로 b=0이고 j와 F의 내적이 0이다. 기존 V175의 C² affine-momentum eigenfunction 분류와 달리 F에는 임의 고차 momentum-chaos 성분을 허용한다.
4. **V178.2 CLOSED — 실제 Drude 투영에 대한 귀결.** 원래 역시간 대칭 Θ가 Koopman 불변투영 Π0와 교환하므로 F=Π0j는 momentum-odd이다. <j,F>=||F||²에서 d_N>0 ⇒ ||H3 F||>0이 따른다.
5. **V178.3 CLOSED, 명시된 Sobolev 영역 한정 — 가중 solenoidal strain 항등식.** H¹ 및 본문에 적힌 가중 L² 적분가능성이 있을 때 weighted integration by parts로 2||Sym∇b||² = ||∇b||² − T^{-1}E[bᵀ Hess U b]. c의 가중 발산 G가 L²이면 ||G||²=4||Sym∇b||². 임의의 불변 L² 함수에 H¹ 정칙성이 자동으로 성립한다고 주장하지 않는다.
6. **원래 모형의 비교 예제 CLOSED.** 서로 다른 원자 좌표 i,j에서 b_i=∂_jU, b_j=−∂_iU는 div_μ b=0이지만, 인접 원자에서 ∂_i b_i=−Omega²−3g(q_i−q_j)²≠0이다. 그러므로 0차 보존식만으로 1차 chaos 소멸을 주장하는 추론은 성립하지 않으며 2차 방정식이 실제로 필요하다.

## 남은 정확한 연결

- `NOT CLOSED` — 일반 불변함수에서 3차 Hermite 성분이 실제로 소멸한다는 정리. 이번에는 오히려 양의 Drude를 가지려면 3차 성분이 필수임을 증명했다. 두 명제를 혼동하지 않는다.
- `NOT CLOSED` — 전체 볼륨에 균일한 low-frequency/invariant-current 제어 및 벌크 D_g=ρ_g({0})=0.
- `NOT CLOSED` — lim_{η↓0} K_g(η)∈(0,∞)와 N² 비균일 Gibbs Fourier 열류 치환.
- `NOT CLOSED` — 실제 수치에서의 Gibbs 표본추출 총변동 거리 및 ODE 전시간 잔차의 인증. V177 원장 유지.

## 검산과 보존 범위

`verify_v178.py`의 SymPy 기호 항등식 17개 PASS: 저차 Hermite 기대값, 5차 이상 성분의 저차 투영 소거, 조화계 회전 불변량, 3차 chaos의 비자명성, 비선형 가중 solenoidal 예제, harmonic Bochner 항등식. 이 검산은 증명에 대한 보조 검산이지 벌크 Drude 소멸에 대한 실험이 아니다.

V177 502쪽에서 V178 504쪽으로 증가했다. 이전 원고의 PDF 2–14, 23–502쪽은 텍스트 동일. 15–22쪽의 참조/목차는 새 정리 삽입에 따른 갱신이다. 기존 501쪽의 주장·증명 본문을 삭제하거나 변경하지 않았다.
