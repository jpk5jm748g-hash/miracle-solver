# V179 엄밀 증명 감사 보고서 — Direct Hamiltonian Thermal

날짜: 2026-11-07 KST. 저자: Han Jae Jun (Chungnam National University).
원본: `DIRECT_HAMILTONIAN_THERMAL_V178_SLIM_CUMULATIVE_20261106.zip`.

## 동일 물리 모형

- 3차원 주기 T³ 및 실제 반사(Möbius) 그래프에 동일한 pinned quartic Hamiltonian을 사용했다.
- 온도 T, pinning ν>0, 조화 결합 Ω>0, 원래 사차 결합 g>0. 운동량은 정확히 독립 Gaussian N(0,T I). 외부 잡음·자기조정 산란·열욕조를 추가하지 않았다.
- 고전 Koopman Liouville 연산자 L=p·∂_q−∇U·∂_p, 원래 열류 j=p·a(q)를 유지한다.

## 명시적 국소 증명 및 판정

1. **CLOSED (V179.1): 모든 짝수 차수의 약한 Hermite 항등식.** 모든 운동량-홀수 F∈ker L∩L²에 대해 계수 c^(m)=T^{-m}E[:p^m:F|q]를 정의하고, 각 짝수 n≥2에서 `Σ_a ∂_{i_a}c^(n−1)_{I\i_a}+T∂_k c^(n+1)_{kI}−U_kc^(n+1)_{kI}=0`을 분포 의미로 증명. n=0 보존식도 정확하다. n≥4는 기존 V178에서 미포함된 차수다. 임의 L² 불변함수의 매끄러움 가정 불필요.
2. **CLOSED (V179.2): 짝수 Hermite 시험함수의 실제 Liouville 그래프 코어.** H의 coercivity→모든 궤도 완전성→에너지 절단→compact-support mollification→Gaussian OU 다항식 밀도 순으로 보인다. 따라서 모든 짝수 차수 시험함수를 소거하는 L² 홀수함수는 진짜 불변량이다.
3. **CLOSED (V179.3): 유한 Hermite 차수에 대한 단조 상한의 완전성.** 차수 2R+1까지의 함수를 대상으로 한 정확한 약한 계층 최적화 상한 U_R이 `m_N≥U_0≥U_1≥...≥d_N`이고, 약한 콤팩트성과 위 코어를 이용하여 `U_R→d_N`을 증명. 고차 chaos를 0으로 가정해 원래 물리 모형을 바꾸는 추론이 아니다.
4. **CLOSED (V179.4): 유한 Gram 행렬 및 희소 블록.** 정규화된 Gibbs 내적에 대해 `Q_M(r)=m−v^T(G+r²H)^†v`가 유한 시험함수 공간에서의 exact minimum. n차 Hermite Liouville 도함수는 n±1차만 가지므로 G는 짝수차수별 블록 삼중대각, H는 블록대각, v는 0·2차 블록만 지지. `Q_M(r)↓rK_N(r)` 및 `Q_M(0)↓d_N`; 이 spectral/variational 부분은 V114·V139의 기존 정리를 **새로운 유한 Hermite Gram 실현**으로 변환한 것이며 원래 명제를 새 발견으로 주장하지 않는다.
5. **CLOSED (V179.5): 벌크 Drude 0과 원래 유한규격 시험함수열의 필요충분 연결.** 기존 V155·V156의 공분산 전달범위를 명시적으로 사용하여 N=n^4, r=1/n, S=n²에서 `|rK_N(r)−rK_g(r)|≤ε_N(1−e^{-n})+2m_*e^{-n}→0`. 따라서 `D_g=0 iff there exists an even finite-Hermite ψ_n with ||j_N−L_N ψ_n||²+n^{-2}||ψ_n||²→0`. 이 동치만 증명되었고 **필요한 실제 ψ_n 열을 구성했다는 주장은 없음**.

## 표준물리와 결합된 정확한 미종결 연결

- **NOT CLOSED:** 실제 g>0 해밀토니안에서 위 finite-Hermite 정규화 잔차의 소멸(임의의 n에 걸친 하나의 명시적 해법 + 격자균일 상계). 따라서 벌크 D_g=0 자체도 미증명.
- **NOT CLOSED:** 낮은 주파수 스펙트럼 질량 `ρ_g([-r,r])/(2r)→a_g∈(0,∞)` 또는 동치인 양의 유한 DC 열전도도 극한.
- **NOT CLOSED:** 비균일 Gibbs 상태에서 N² 시간까지 전개되는 비선형 Fourier 국소 열류 치환.

## 정확 검산과 보존

- `verify_v179.py`: 단일 자유도 Wick 직교성·짝수차수 약한 방정식(0,2,4,6,8,10)·각 차수 외부 성분 소거·quartic Liouville Hermite 블록·유한 skew-generator Gram 규격·양의 저주파 창·PDF 기존 본문 보존 등 총 173항 PASS.
- 검사용 5차원 skew-adjoint 행렬은 **대수 검산용**이며 실제 3D quartic 무한시간 동역학을 실험한 것이 아니다.
- V178의 504쪽→V179의 507쪽. V178의 기존 2–504쪽 텍스트 전부(503/503쪽) 변경 없음. 추가 증명은 V179 누적본 505–507쪽.
- 종결 판정은 수학적 국소 항등식/변분/극한 연결에 한정하며, 수치 검산 수를 물리학의 전역 완전증명으로 확대하지 않는다.
