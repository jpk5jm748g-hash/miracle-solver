# V158 — 저주파 octave Fejér 양방향 판정 및 실제 Hamiltonian 열수송 증명 감사

2026-11-01 KST · Han Jae Jun · Chungnam National University

## 고정한 원래 미시 물리계

원래의 3차원 pinned quartic nearest-neighbor Hamiltonian
H = (1/2)Σ(p_x²+ν²q_x²) + Σ_edge[(Ω²/2)(q_y-q_x)² + (g/4)(q_y-q_x)^4]
및 실제 winding heat current j=J/√(N³), 두 원래 주기/반사 그래프, 정준 Gibbs 분포와 결정론적 시간발전만 사용한다. g,T,ν,Ω>0은 고정한다. Gaussian Gibbs, T³, Möbius 반사, solid torus boundary 설명을 대체 또는 수정하지 않는다.

## V158 신규 4개 local 결과

1. **V158.1 CLOSED — 시간 구간 평균에 의해 영점 없는 양의 스펙트럼 필터.**
   A_ρ(R)=(1/R)∫_R^{2R} F_ρ(t)dt.
   모든 유한 양의 even measure ρ에 대해
   (1/(32π)) K_ρ(1/R) ≤ A_ρ(R) ≤ (15/(4π)) K_ρ(1/R).
   증명의 핵심은 f(x)=(1+x²)/(2π)∫_1² s sinc²(xs/2)ds 이다. |x|≤1, 1≤|x|≤3, |x|≥3을 각각 직접 다루어 f≥1/(32π) 및 f≤15/(4π)를 얻었다. 적분된 Fejér 필터는 어떤 유한 주파수에서도 영점이 없다. 또한 (4π/(3R)) A_ρ(R)→ρ({0})를 지배수렴으로 얻었다. 비선형 혼합 가정이 없다.
2. **V158.2 CLOSED_FROM_V156/V155/V157 — 실제 반사 격자 유한 궤도에서 벌크 Green–Kubo 응답의 양방향 판정.**
   R_N=√(N/log N)/(log N)^ε, ε>0일 때 실제 격자의 A_{Y,N}와 벌크 A_g의 차는
   δ_{M,N}=O((log N)^(-2ε)+(log N)^(1-ε)/√N)이고 주기 격자는 임의 고정 역다항 차수로 0에 수렴한다.
   (4π/15)(A_{Y,N}−δ_{Y,N})_+≤K_g(1/R_N)≤32π(A_{Y,N}+δ_{Y,N}).
   이로부터 실제 반사 궤도 A_{M,N}의 점근 유계성 ⇔ 벌크 K_g(η)의 η↓0 점근 유계성이 나온다. 이는 유계성 값 자체의 증명이 아니라 **필요충분 판정**이다.
3. **V158.3 CLOSED_FROM_V93/V157 — 임계 대각선에서 DC 극한의 정확한 동치.**
   κ∈[0,∞)에 대해 lim_N F_{M,N}(R_N)=κ ⇔ lim_{η↓0}K_g(η)=πκ.
   F_g(t)에 대한 V93 Lipschitz |B_g(t)−B_g(s)|≤3m_g|t−s|, R_{N+1}−R_N→0, V157 transfer, V93 positive Tauberian theorem을 명시적으로 사용한다. κ=0은 V157의 양의 Fejér–Poisson 일방향 부등식으로 직접 처리한다. κ가 유한하면 Drude atom 0이며, κ>0이면 K_g(0+)/T²=πκ/T²>0.
4. **V158.4 CLOSED_FROM_V93 — 원래 Liouville current-force의 시간 평균 장부.**
   2π A_{Y,N}(R)=(3/2)m_{Y,N}R−g²Q_{Y,N}(R),
   Q_{Y,N}(R)=(1/R)∫_R^{2R}(dt/t)∫_0^t(t−s)||∫_0^s U_uGdu||²ds, G=g⁻¹Lj.
   따라서 실물 비선형 모델의 DC 유계성이 강제되려면 (3/2)m_{M,N}R_N−g²Q_{M,N}(R_N)=O(1)이 필요충분. 이 O(1)의 **실제 성립은 증명하지 않았다**.

## 입증 종결과 비종결의 정확한 접점

- **CLOSED:** V158.1 의 모든 양의 스펙트럼에 대한 비조건부 해석 정리, V158.4 의 원래 Hamiltonian에 대한 정확한 항등식.
- **CLOSED_FROM_INHERITED_THEOREMS:** V158.2/3 의 유한–벌크 비교와 DC 극한 동치. 각각 V156 및 V93/V157의 이미 명시된 정리를 입력으로 삼았다.
- **NOT CLOSED:** 원래 고정 g>0에서 limsup_N A_{M,N}(R_N)<∞, lim_N F_{M,N}(R_N)=κ∈(0,∞), D_g=0, 양의 유한 DC, 비균일 Gibbs에서의 N² 비선형 Fourier PDE. V158 원장에는 이러한 명제를 결론으로 삽입하지 않았다.

## 전산 감사 범위

verify_v158.py는 SymPy 지수 항등식 4개, 60,001 스펙트럼 비율 격자 검사, zero-frequency limit, 독립 cosine-integral 계산, 양의 원자 스펙트럼 1,000개, g=0 원래 주기 3D Hamiltonian (N=3,4,5) 보존식 및 드루드 정규화 검산을 수행한다. **총 10개 검산 범주 PASS.** 검사는 순수 양의 스펙트럼 및 조화 참조의 실수/대수 경계이며, g>0 Hamiltonian의 미시적 확산·혼합이나 전역 Fourier 정리를 검증하지 않는다.

## 누적본 보존 및 페이지

V157 이전 수학적 본문과 157개별 부록 등은 삭제하지 않았다. 상위 LaTeX는 제목·초록 새 단락·마지막 V158 input만 변경했고, V157 SLIM 파일 중 이전 통합 PDF·최상위 원고·만료된 manifest/SHA4개만 회전 교체하였다. V158 integrated PDF 456쪽; 신규 V158 증명은 454–456쪽에 들어 있다. 기존 본문 텍스트와 도표의 소거 없음.
