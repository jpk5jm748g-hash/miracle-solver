# Direct Hamiltonian Thermal V182 — 국소 증명 감사 및 최종 판정

2026-11-11 · KST | Han Jae Jun | Chungnam National University

## 원래 물리계 / 변경 여부

- 원래의 3차원 핀닝 사차 Hamiltonian, 온도 T>0, 결합 g>0, ν>0, Ω>0 유지.
- 주기 T³와 반사 Möbius 몫의 실제 3V개 물리 결합 모두 사용.
- Gibbs 시간발전은 정확한 결정론적 Liouville 연산자 L; 확률적 충돌·마찰·열욕·혼합성 가정 없음.
- V181의 4차 보정 및 전류분산 정의와 동일한 정규화 사용.

## CLOSED 1 — 새로운 위치 의존 4차 Hermite 보정

\[\Xi_4=\mathsf H_4(L^2\Phi_4)
=-\mathsf H_4[(\nabla^2U(q)p)\cdot\nabla_p\Phi_4].\]

\[\langle\Phi_4,\Xi_4\rangle=-\|L\Phi_4\|^2=-A.\]

실제 전방향 Hessian U''=ν²I+Σ_{b∈E}(Ω²+3gδ_b²)e_b e_b^T와 Gaussian 부분적분으로
\[ \langle\Phi_4,\Xi_4(q,\cdot)\rangle_{\gamma_T}
=-4ν²\Gamma-T\sum_{b∈E}(Ω²+3gδ_b²)\|D_b\Phi_4\|_{\gamma_T}² .\]
양의 사차 계수와 비영 종방향 미분으로 이 조건부 함수가 q에 비상수이며, 따라서 Xi4는 Phi4의 상수배가 아니다. Cauchy–Schwarz의 엄격성을 이용해
\[\Gamma B-A²>0,\quad \Gamma=\|\Phi_4\|²,\quad B=\|\Xi_4\|².\]

## CLOSED 2 — 4차 채널 추가의 엄격 잔차 감소

V181의 양의 Gram 행렬 및 정확한 교차항
\[\langle LQ,L\Xi_4\rangle=A,\quad \langle L\Phi_4,L\Xi_4\rangle=-B,\quad \langle j,L\Xi_4\rangle=0\]
으로 유한격자 최적 잔차의 엄격 개선을 증명함:
\[R_{2,4}-R_{2,4,\Xi}\ge S_2²(\Gamma B-A²)²/(\Delta² C)>0.\]
모든 양은 실제 Gibbs 다항식 내적이며 C=||L Xi4||², Δ=A₂A-Γ²>0.

## CLOSED 3 — 전체 3차원 6차 Hermite 채널

\[\Phi_6=\mathsf H_6(L²\Xi_4)=-6g\mathsf H_6\sum_{b∈E_Y}(\Delta_bp)^3 D_b\Phi_4.\]

**중요 정정:** 종방향 결합만 사용한 39,191,040 g⁴T⁶는 원래 3차원 물리계의 6차 노름이 아님. 두 횡방향 사차 결합을 반드시 포함해야 함.

전체 3V개 결합의 6차 단항식에 대해 정수 Wick 계수 및 인수분해된 Gaussian 적분을 계산한 원식:
\[\Phi_6=-36g² V^{-1/2}\mathsf W_{6,T}(\mathcal P_6),\quad
\mathcal P_6=\sum_{(u,v)∈E}(p_v-p_u)^3(\partial_{p_v}-\partial_{p_u})\mathcal P_4.\]

정확한 제곱노름:

| 원래 격자 | 전체 3D 노름 / (g⁴T⁶) |
|---|---:|
| N=3, T³ | 190,916,352 |
| N=3, 반사 몫 | 186,810,624 |
| N≥4, 양쪽 | 184,757,760 |

모든 N≥3에서 \(\|\Phi_6\|²\ge184,757,760g⁴T⁶>0\).

증명의 계수 원장(정확한 Wick 가중합 / V)은 지수분할별로 (5,1):105,840, (4,2):7,776, (4,1,1):15,552, (3,2,1):13,392(N≥4)/18,144(N=3 주기)/14,976(N=3 반사). 각 단항식은 최대 세 정점만 포함하고, 가능한 동일 단항식의 중첩을 결정하는 유한 국소 패턴만 열거하면 충분함. N≥9는 무한 격자 또는 반사 glide-cover의 국소 패턴과 일치하며 N=3..8은 독립 정수 전개로 완전히 확인함.

## CLOSED 4 — 6차 보정의 추가 엄격 감소

\[\langle L\Xi_4,L\Phi_6\rangle=-\|\Phi_6\|²=-\Gamma_6<0.\]
다른 이전 보정 Q, Phi4의 Liouville 이미지와 L Phi6는 Hermite 직교. 첫 번째 새 보정의 실제 최적계수 c_Xi ≠0 이므로
\[R_{2,4,\Xi}-R_{2,4,\Xi,6}\ge c_\Xi²\Gamma_6²/\|L\Phi_6\|²>0.\]
이는 원래 Hamiltonian 전류에서 실제로 더 작은 유한격자 잔차를 구성하는 증명임.

## 기호 및 계산 검증 (증명과 구별)

`python verify_v182.py`: 정확한 정수/분수/SymPy 항등식 **407,159건 통과**, 실패 0. 본래 N³=27,64,125,216,343,512,729의 주기·반사 원래 격자 각각 14개에서 종방향/횡방향 전체 결합을 전개. 독립적인 두 구현 (P4의 직접 미분 vs A_x 필드)을 비교하고 N=3부터 9까지 모든 단항식 유형별 계수를 검산. 별도의 3-site SymPy Liouville top-chaos 항등식도 검산. 수치 검산은 영시간 무한체 극한의 증거가 아님.

## 실제 남은 논리적 접합

V182는 고정 유한격자에서 엄격한 다단계 잔차 감소만 증명한다. 그 감소가 N=n^4, r_n=1/n의 \(\|j-L\psi_n\|²+n^{-2}\|\psi_n\|²\to0\)를 뜻하지 않는다. 다음은 여전히 **NOT CLOSED**:

1. 원래 벌크 열류의 Drude 원자 \(D_g=0\).
2. \(0<\lim_{\eta\downarrow0}K_g(\eta)<\infty\).
3. 비균일 Gibbs 초기자료에서의 \(N²\) 비선형 Fourier 열류 치환 및 PDE 극한.

증명되지 않은 감쇠율, 임의 산란시간, 동역학적 ergodicity를 무단 가정하지 않음.
