# Direct Hamiltonian Thermal V177 — 증명 감사

**기준:** 2026-11-06 KST · Han Jae Jun · Chungnam National University

## 1. 대상과 기존 원고 의존성

원래 Hamiltonian (H):

\[
H_{Y,g}=\tfrac12\sum_xp_x^2+\tfrac{\nu^2}{2}\sum_xq_x^2+
\sum_{\langle x,y\rangle\in E_Y}\bigl[\tfrac{\Omega^2}{2}(q_y-q_x)^2+\tfrac g4(q_y-q_x)^4\bigr],\quad g,T,\nu,\Omega>0.
\]

원래 주기 `T³` 및 반사 Möbius 몫 격자에 동일하게 적용한다. 열류는 `j=J/N^(3/2)`. 물리적 무작위 충돌이나 새 산란항은 없다. **V175의 원래 Hamiltonian 유한격자–벌크 공분산 비교와 Drude 상계**, **V176의 격자시계 오차 및 전류 L⁴ 분산 상계**를 명시적인 입력으로 사용한다.

## 2. V177.1 — 원래 Drude 질량의 적외선-잔차 없는 단측 신뢰상계: CLOSED

실제 Gibbs 원래 궤적의 유한시점 가중 열류 제곱 `Q^h`를 사용한다. `Z=j(0)^2-Q^h/log2`. V176의 4차 전류 모멘트로 `Var(Z) <= sigma_n²`, `sigma_n=mathfrak J_4(1+6 log n/log2)`. 독립된 Gibbs 초기조건 `B*m`을 `B`개 그룹으로 나누고 그룹 평균의 중앙값을 취한다. `m >= 4 sigma_n²/tau²`이면 Chebyshev로 한 그룹 실패확률 ≤1/4; `B >= 8 log(1/delta)`이면 Hoeffding으로 중앙값 실패확률 ≤delta.

V175의 **단측** Drude 상계 및 V176 시계편향을 이어 붙여

`P[0<=D_g<=MoM_n + epsilon_Y,n*(1+3 log n/(2log2)) + E_n/log2 + C_*/(n² log2) + tau] >= 1-delta`.

**정확한 장점:** 이전 **양측** V176 신뢰구간의 미확정 저주파 `I_g,n=∫_0^(1/n)W_g`가 여기에는 없다. 다만 `epsilon_Y,n`의 실제 계수는 별도 인증이 필요한 입력이다. 양의 spectral toy의 `D=0.23`에서도 단측 인증과 모순이 없다.

## 3. V177.2 — Gibbs 초기표본 다중로그 규모: CLOSED

`tau_n=1/sqrt(log(n+e))`, `delta_n=6 delta/(pi² n²)` 및 V177.1의 그룹 크기 규칙을 적용한다. `sigma_n=O(log n)`이므로 그룹 크기 `m_n=O((log n)^3)`, 그룹 개수 `B_n=O(log n)`, 전체 독립 Gibbs 초기표본은 `M_n=O((log n)^4)`이다. 이전 V176 `M_n=n^6`에서 표본 횟수를 감소시킨다. `∑delta_n<∞`, V175·V176에 따른 **진짜 확률변수 평균** 편차 `E Z_n-D_g ->0`을 합쳐 Borel–Cantelli로 `MoM_n -> D_g` 거의 확실히 증명한다.

단측 상한 `U_n`은 실패확률 합을 `delta` 이하로 두면 동시에 모든 충분히 큰 n에서 `D_g<=U_n`이며 `U_n->D_g`이다. 이것은 미지의 값의 **복원**이지 `D_g=0`이라는 결론은 아니다. 격자 부피 `n^12`, 궤적당 `n^8` 시점 평가 비용은 그대로이다.

## 4. V177.3 — 원래 Hamiltonian의 수치 ODE 미분잔차 인증: CLOSED (정확한 잔차·에너지 enclosure를 입력으로)

원래 양의 quartic bond 및 pinning 때문에 에너지 sublevel은 볼록하다. 원래 격자 각 점의 차수 ≤6, `H<=E`이면 `|q_y-q_x|<=(4E/g)^(1/4)`, `||p||<=sqrt(2E)`이다. `M_E=Omega²+3g(4E/g)^(1/2)`이면 Hessian `||∇²U|| <= nu²+12 M_E`이고 Hamiltonian 벡터장 Lipschitz `L_F=max(1,nu²+12 M_E)`이다. 진짜 궤도 `z(t)`와 연속 보간된 숫자 궤도 `ztilde(t)` 사이에 **전 시간 유효한** 잔차/에너지 상계를 제시하면, Grönwall로 `||z-ztilde|| <= exp(L_F S)*(initial_error+∫||residual||)`.

실제 longitudinal permutation `S`에 대해 `j=-[(I+S)p] dot f((S-I)q)/(2sqrt(V))`를 사용하면, `|j|<=J_E`, `Lip(j)<=L_j(E,V)`를 직접 계산할 수 있다. 한 궤도의 finite-mesh Drude 추정량 오류는

`|Z_numeric-Z_exact| <= (2 J_E xi + xi²)*(1+6 log n/log2)`.

이 식은 **일반 floating-point 적분을 인증했다고 말하지 않는다**. 오차가 닫히려면 실제 코드가 연속 구간의 Hamiltonian energy/ODE residual, 정확한 초기조건 enclosure를 제공해야 한다. Gibbs 표본 분포의 total-variation 차이 `zeta_n`을 따로 인증하면 M회 표본에 대해 실패확률 추가량 ≤`M*zeta_n`임도 엄밀하다.

## 5. 수학/수치 검증과 보존

`verify_v177.py`: **571 PASS**. 구성은 양의 스펙트럼 Drude 양수 예제(`D=0.23`) 37건, 중앙값/표본비용 검산 24건, heavy-tail 중앙값 예제 50건, 실제 N=3 주기 3D quartic Hamiltonian의 원래 열류·볼록 에너지·Jacobian/ODE 검산 454건, 시간필터 검산 6건이다. 이 검산은 finite N 및 toy frequency에 한정되며 **벌크 Drude 동역학의 무한시간 소산 실험이 아니다**.

누적 PDF 502쪽. V176 PDF 499쪽 중 표지 1쪽을 제외한 **498/498쪽 PDF 텍스트 일치**; V177 부록은 500–502쪽. A4 렌더 확인. 슬림 ZIP은 **기존 누적 PDF 및 임시 빌드 캐시를 제외**하고, 새 본문 PDF, 신규 증명 3쪽, 원고/이전의 참조 소스·도형, 검증 코드를 수록한다. 파일별 SHA-256 및 ZIP CRC 검사에 대한 독립 검증 로그를 포함한다.

## 6. 최종 원장

- **CLOSED:** V177.1–V177.3 및 수치 오차 전달 V177.4; 기존 V175/V176의 명시된 정리를 전제로 함.
- **NOT CLOSED:** 원래 `g>0`에 대해 `D_g=0`이라는 동역학적 영점.
- **NOT CLOSED:** 원래 열류 `W_g(eta)`의 `eta->0` 양의 유한 극한.
- **NOT CLOSED:** 비균일 Gibbs에서 실제 시간 `N²`의 비선형 Fourier 에너지장/열류 치환.
- **NOT CLOSED (실행 인터페이스):** `epsilon_Y,n`의 수치적 유효 상수, 정확한 Gibbs 표본 추출 인증, 실제 사용한 ODE 솔버의 연속 잔차 enclosure.

## 7. 독립 ZIP 재컴파일

별도 임시 폴더에 V177 ZIP을 새로 압축 해제하고 `pdflatex` 3회 실행. 패키지 원본 PDF와 재컴파일 PDF의 페이지 수는 각각 **502쪽**, 추출된 본문 텍스트 비교는 **502/502쪽 일치**. 현재 PDF·부록만 수록하고 이전 버전의 누적 PDF, 과거 개별 증명 PDF, 옛 ZIP은 제외함.
