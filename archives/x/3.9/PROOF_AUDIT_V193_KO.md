# V193 직접 Hamiltonian 열류 증명 감사

날짜: 2026-11-20 (KST). 저자: Han Jae Jun, Chungnam National University.

## 연구 대상
원래 3차원 pinned quartic Hamiltonian, ν, Ω, g, T>0. 주기 T³ 및 반사 Möbius 격자, N≥3. 원래 정규화 종방향 순환열류 j. 가정한 충돌·혼합·마르코프 산란 없음.

## CLOSED 원장

1. **V193.1 평균힘 격자 Hamiltonian:** 정확한 한 사이트 조건부 Gibbs 적분으로 U_eff=-T log ∫exp(-U/T)dq_y 구성. ∂U_eff=E_y∇U, Hess U_eff=E_y Hess U - T^{-1}Cov_y(G,G), Hess U_eff≥ν²I(Prékopa). 이는 평형 주변분포의 Hamiltonian이며 원래 외부변수의 자동 시간발전과 동일하다는 뜻은 아님.
2. **V193.2 진정한 Liouville 사영:** Π_y LF=L_effΠ_yF+M_yF; M_y F=Σ_{z∼y}[p_z Cov_y(F,G_z)/T-Cov_y(G_z,∂_{p_z}F)]. 조건부 적분은 q_y,p_y 전부에 적용. 내부 1자유도 Gibbs 적분의 Liouville 항은 적분 부분적분으로 정확히 상쇄.
3. **V193.3 실제 순환열류의 비영 메모리:** j=Σp_xa_x. A_zx=Cov_y(G_z,a_x), B=(A+A^T)/2. M_yj=T^{-1}Σ B_zx(p_z p_x-Tδ_zx), ||M_yj||²=2E||B||_HS². z=Sy에서 B_zz=-(2√V)^{-1}Var_y W(q_z-q_y).
4. **단일 사이트 및 전역합 양의 하한:** ℓ=√T/ν, Ξ=1/2+48Ω²/ν²+384gT/ν⁴, v*=2ℓ²exp(-Ξ)/(3√(2π)). E_y={max_{x∼y}|q_x|≤3ℓ}, P(E_y)≥1/3. 조건부분산 Var_y q_y≥v* on E_y; Var_y W≥Ω⁴Var_y q_y. 따라서 ||M_yj||²≥Ω⁸v*²/(6V); Σ_y||M_yj||²≥Ω⁸v*²/6>0. 전체 3차원 결합 6개와 원래 모노드로미를 포함.

## 증명 강도 및 범위
계수는 명시된 원래 퍼텐셜·온도·결합에서 유도; 임의의 혼합성, 붕괴율, 에르고드성 가정이 없다. 사영 메모리의 **순간** 노름에 관한 결과이며 소산율·에너지 열화·장시간 상관 감소·Drude 소멸을 의미하지 않는다. V19 기존 configuration-Hodge 하한이나 V192 국소 잔차 하한을 재포장하지 않고, 실제 순환열류 자체의 사영 메모리 연산자를 추가로 계산한 결과다.

## 검증
`verify_v193.py`: symbolic Gaussian Wick, original 3D periodic/reflected graph N=3..8, 6-bond one-site conditional Gibbs quadrature, covariance/force sign checks, exact positive bound, 총 12,033 PASS. 이 검증은 수치적 적분과 대수이며 무한시간 원래 물리 흐름 시뮬레이션 인증이 아님. PDF A4 539p, V192 표지를 제외한 기존 536p 모두 추출 텍스트 536/536 일치. 신규 영문 증명 538–539쪽.

## NOT CLOSED (원래 3개 최종 목표)
- 벌크 Drude 질량 D_g=0
- 양의 유한 DC 열전도도
- 실제 비균질 Gibbs 자료의 t=N² 비선형 Fourier 법칙

새로운 비영 메모리는 이들 목표의 대체 증명이 아니다. 이를 실제 장시간 적분에 연결하려면 **원래** 동역학의 메모리 상관함수/영주파수 제어가 요구된다.
