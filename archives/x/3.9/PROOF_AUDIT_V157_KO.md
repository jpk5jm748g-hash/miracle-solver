# V157 — 임계 주파수 Fejér 열류 관측과 DC 판정 증명 원장

**2026-11-01 KST · Han Jae Jun · Chungnam National University**

## 1. 원본 모델과 선행 정의의 보존

3차원 pinned quartic nearest-neighbor deterministic Hamiltonian, 고정 g,T,ν,Ω>0, 원래 T³/반사 K×S¹ 격자 및 정준 Gibbs와 정규화 전체 winding heat current를 일절 변경하지 않았다. 새로운 산란모형·마찰항·ergodicity·시간혼합 가정은 추가하지 않았다.

V92: 유일한 양의 벌크 현재 스펙트럼 ρ_g, C_g, K_g.
V155: R=N/[(log N)u_N]에서 주기 격자 O_k(N^-k) current covariance 비교.
V156: 동일 시간범위에서 반사 격자 O(1/u_N+(log N)^1.5/N) covariance 비교.
V151: 시간평균 제곱으로 Drude를 읽는 양의 함수 자체는 이미 있음.
V119: Helfand–Abel 적분 및 서브가법성은 이미 있음.

## 2. 신규 국소 증명

**V157.1:** 실제 열류의 비정규화 Fejér 관측량

F_{Y,N}(R) = [2πR]^-1 E | ∫₀ᴿ j_{Y,N,g}(Φ^t z) dt |²

는 정확히

F_{Y,N}(R) = (2π)^-1 ∫_{-R}^R(1-|t|/R)C_{Y,N}(t)dt

이며 벌크에서는 F_g(R)=∫ R/(2π) sinc²(ωR/2) dρ_g(ω). 따라서 sup|C_{Y,N}-C_g|≤e이면 |F_{Y,N}-F_g|≤Re/(2π). 이는 시간적분 핵이 유한지지이므로 Abel tail 항이 전혀 없다는 정확한 장점이 있다.

**V157.2 (신규 임계 연결):** R_N=√(N/log N)/w_N, u_N=w_N √(N/log N), w_N→∞, w_N=o(√(N/log N)) 및 R,u eventual monotonic. 기존 V156을 대입하여

|F_{M,N}(R_N)-F_g(R_N)|≤C[w_N^-2+(log N)/(√N w_N)]→0.

명시적 w_N=(log N)^ε에서는 주파수 해상도 R_N^-1=N^-1/2(log N)^(1/2+ε), 절대 오차 O((log N)^(-2ε)). 주기 격자는 임의의 다항 차수로 오차 소멸.

**V157.3 (정확한 양의 커널 부등식):** x∈ℝ에 대해 (1+x²)sinc²(x/2)≤5. 따라서 F_g(R)≤[5/(2π)]K_g(1/R). 이는 임의의 양의 스펙트럼에 대해 유효하며 물리적 시간혼합을 전제하지 않는다.

**V157.4 (신규 실제 유한계 단일 대각선 DC 인증 조건):** R_N=√N/(log N)^(1/2+ε), F_N=F_{M,N}(R_N), F_-=liminf F_N, F_+=limsup F_N일 때

(2π/5)F_- ≤ liminf_{η↓0}K_g(η) ≤ limsup_{η↓0}K_g(η) ≤ πF_+.

증명의 위쪽 핵심은 R_{N+1}-R_N=o(1), bulk Helfand √V의 서브가법성, V(t)=2πtF_g(t), 그리고 K_g(η)=(η²/2)∫₀∞e^-ηt V(t)dt이다. 아래쪽은 V157.3 및 positive Lorentzian kernel ratio의 연속 지수 비교다. 실제 finite trajectory F_N의 유계성과 bulk Abel K_g의 소규제 유계성은 필요충분. 이 조건이 성립하면 물리적 bulk D_g=0. 그러나 F_N 유계성 자체를 증명했다고 주장하지 않으며, 물리적 K_g 수렴 또는 3D Fourier hydrodynamics도 새로 얻지 않았다.

**V157.5:** 같은 대각선의 기존 V151 Drude readout을 새 임계 해상도에 맞춰 2πF_{Y,N}(R_N)/R_N→D_g로 확장. 이는 D_g=0이란 값 증명과 구별한다.

## 3. 독립 검산 및 정확한 경계

- `verify_v157.py`: sympy로 6개 스케일 항등식 확인, 20만개 양/음 실수 로그점에서 Fejér–Poisson 커널 부등식 확인, 독립 양의 원자 스펙트럼 500개에 대해 time/spectral 양립성과 반응 부등식 점검, 원점 원자 readout 검사. **총 9개 검산 범주 PASS**. 스펙트럼 입력은 추상 예제이므로 실제 quartic g>0 time mixing 검사가 아니며, 수학적 증명을 대체하지 않는다.
- V156까지 원래 본문·개별 부록·코드 및 도면 보존. 새 V157 부록·검산 코드·감사기록만 누적.
- V119/V151의 이전 정리를 신규 증명으로 이중계상하지 않음. 신규 내용은 반사 Fejér log 임계 수치 전파와 이 계열의 단일 실제 궤도 대각선 DC 응답 동치.

**CLOSED (V92/V155/V156 선행 정리를 명시적으로 입력한 추론)**: Fejér 정리, 임계 reflected transfer, 양의 커널 비교, 단일 대각선과 bulk bounded-DC의 정확한 동치 및 조건부 Drude 소멸.

**NOT CLOSED (원래 물리적 결론 자체)**: (i) 원래 g>0 해밀토니안에 대해 실제 F_N의 상한, 따라서 무조건 D_g=0; (ii) 실제 0<lim_{η↓0}K_g(η)<∞; (iii) 원래 비균일 온도장 N² 시간의 비선형 3D Fourier PDE.
