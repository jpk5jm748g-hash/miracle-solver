# V164 — 실제 비선형 Hamiltonian의 비평형 분포 최적거리 증명 감사

**기준:** 2026-11-01 KST. 원래 3차원 pinned quartic Hamiltonian, 주기 T³ 및 반사 몫 격자. **원고 전체 470쪽**, 신규 수학은 469–470쪽.

## A. 정확한 정의

- 실제 초기 비균일 Gibbs 밀도: `f_0(z)=Z^{-1} exp[-sum_x beta_x h_x(z)]`, beta_x>0.
- 원래 Hamiltonian 시간발전: `f_t = f_0 o Phi^{-t}`. 인위적 잡음/마찰 없음.
- 원래 운동량 반전: `Theta(q,p)=(q,-p)`, `f_t o Theta=f_{-t}`.
- TV 거리 `TV(f,h)=1/2 int |f-h|`; Hellinger 제곱 `H²(f,h)=1/2 int(sqrt(f)-sqrt(h))²`.
- 짝함수 분포 전체를 최적화하므로, 실제 sitewise local-Gibbs 분포족에서의 최소 오차에 대한 **하한**만 얻는다.

## B. 새 무조건적 정리 3개

1. **V164.1 (all-time exact optimum):**
   `inf_even TV(f_t,h) = TV(f_t,f_{-t})/2 = TV(f_{2t},f_0)/2`, 그리고
   `inf_even H²(f_t,h)=1-sqrt((1+a(t))/2)`.
   `a(t)=int sqrt(f_t f_{-t}) = E_{f0} exp[-(1/2) int_0^{2t} Q(Phi^s) ds]`.
   최적 짝함수 밀도 2개(TV는 산술혼합, Hellinger는 제곱근 혼합)를 직접 구성해 하한의 달성까지 증명.
2. **V164.2 (strict finite-volume curvature):**
   `a(t)=1-(E_{f0}Q²)t²/2+O_N(t⁴)`와
   `inf_even H²(f_t,h)=(E_{f0}Q²)t²/8+O_N(t⁴)`.
   새 다체 혼합 가정이 아닌 진정한 Liouville 반대칭성과 기존 V49/V152의 `E Q²>0`을 사용. 잔차는 **고정 N**에만 적용.
3. **V164.3 (sharp thermodynamic information-onset obstruction):**
   V86의 원래 비균일 Gibbs-thermal-score Gaussian-shift 정리를 명시적 선행 정리로 사용한다.
   `t_N=s/sqrt(m_N)`에서 모든 짝함수 밀도까지 최적화한 TV와 Hellinger 극한은 각각
   `Phi(|s|)-1/2` 및 `1-sqrt((1+exp(-s²/2))/2)`이다.
   온도 분포가 매끄럽고 비상수인 경우 `m_N/G_N >= c_->0`, `G_N asymp N`으로 `t_N=kappa/sqrt(G_N)`에서 모든 국소 Gibbs 근사의 **전역** TV와 Hellinger 오차 하한이 양수가 된다.

## C. 기존 정리와의 중복/독립성

- V55: KL Pythagoras와 짝/홀수 분포의 정보 분해 → 이미 CLOSED. V164의 TV/Hellinger **정확한 전역 최적화**는 V55의 KL 값과 구별된다.
- V86: 초기 상태 `f_0`에 대한 TV/Hellinger Gaussian-shift 극한 → 이미 CLOSED. V164는 비평형 상태를 **모든 짝함수 분포**와 비교하는 전역 `inf`를 정확히 계산한다. V86 자체를 새 성과로 재명명하지 않는다.
- V152: 온도벡터 재설정에 대한 초기 시간접선 장애 → 이미 CLOSED. V164는 고정 N 모든 시간에서의 거리 하한 및 V86을 입력으로 하는 열역학적 경계까지 전개한다.

## D. 정량 검산과 한계

- `verify_v164.py`: 임의 유한 양의 분포 2,500개(각각 8개 짝함수 후보)에서 TV/Hellinger 최적화 불등식, 정확한 최적화 수식 확인.
- 실제 3×3×3 주기 **원래의 조화 극한** `g=0`에서 Hamiltonian 공분산 전파, 시간반전, 전방–역방 친화도/시간 2배 친화도 항등식 및 초기 곡률의 유한시간 수치검사를 실행. 이는 **g>0 장시간 시뮬레이션 인증이 아니며**, V164의 모든 g에 대한 주장은 독립적인 해석적 증명에서 나온다.
- V163 PDF 468쪽과 V164 PDF 첫 468쪽 텍스트 대조: 2–468쪽 전부 정확히 일치, 첫쪽에는 버전명만 갱신. 신규 469–470쪽 가독성 렌더 확인.
- LaTeX 다중 컴파일, 참조 재생성 및 최신 ZIP 무결성 검사.

## E. 두 최종 미해결 연결

**(H)** 실제 고정 g>0 벌크 `K_g(eta)->L_g in (0,infinity)`는 여전히 NOT CLOSED. V92로부터 성립 시 `D_g=0`은 자동이므로 별도 조건을 추가하지 않는다.

**(NE)** 비균일 초기상태에서 N² 시간의 **약한 국소 에너지식별/실제 열류 치환**은 여전히 NOT CLOSED. V164의 전역 밀도 거리 하한은 약한 국소관측량 치환의 불가능성을 의미하지 않는다.

**최종:** V164.1–V164.3은 명시한 V49/V55/V86 선행 정리를 입력으로 CLOSED. 세 원래 물리 목표 전체의 무조건적 Fourier 완전증명은 NOT CLOSED.
