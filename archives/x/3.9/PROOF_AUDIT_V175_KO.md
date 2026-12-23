# Direct Hamiltonian Thermal V175 — 증명 감사 보고서

2026-11-06 (KST) · Han Jae Jun · Chungnam National University

## 원래 모델

정확히 기존 원고의 3차원 pinned nearest-neighbor quartic Hamiltonian을 사용한다. 외부 잡음, 임의 산란율, 완화시간 가정, 열방정식 선결론은 사용하지 않았다. 벌크 현재 스펙트럼은 이전 V92, 유한체–벌크 covariance 전달은 V155·V156, 양의 wavelet 합규칙은 V173·V174를 전제로 한다.

## CLOSED — V175.1: 유한시간 wavelet 근사 및 공분산 비교

\(B_{\eta,S}=\int_0^S(e^{-\eta t}-2e^{-2\eta t})U_tj\,dt\), \(Q_{r,R,S}=3\int_r^R\eta\|B_{\eta,S}\|^2\,d\eta\)이다. \(S\ge(\log2)/r\)에서 다음을 증명했다.

\[
\left|Q_{r,R,S}-\int_r^RW_\rho(\eta)\,d\eta\right|
\le \frac{3m}{rS}(e^{-rS}+\tfrac12e^{-2rS}).
\]

\(\epsilon=\sup_{|t|\le S}|C_1(t)-C_2(t)|\)일 때
\[
|Q_{r,R,S}^{(1)}-Q_{r,R,S}^{(2)}|\le\frac{3\epsilon}{4}\log(R/r).
\]

핵심은 이중시간 covariance의 시간차가 \(|t-s|\le S\)라는 사실이다. 따라서 무한시간 전달을 가정하지 않는다.

## CLOSED — V175.2: 실제 유한격자에서 벌크 Drude 질량 복원

정수 \(n\ge2\)에서 \(N_n=n^4\), \(S_n=n^2\), regulator 적분구간 \([1/n,n]\)을 선택한다. V155·V156에서 \(u_N=\sqrt N/\log N\), \(R_N=\sqrt N\)는 허용되는 선택이다. 따라서

\[
\epsilon_{T,n}=O_h(n^{-4h}),\qquad
\epsilon_{M,n}=O(\log n/n^2).
\]

이번 wavelet 전달 오차는 \(\frac32(\log n)\epsilon_{Y,n}\)이며 절대 가합적이다. clock 절단 오차는 \(E_n=(3m_*/n)(e^{-n}+e^{-2n}/2)\) 이하이다.

\[
\lim_{n\to\infty}Q_{Y,n}=(\log2)(m_g-D_g),\qquad
D_g=\lim_{n\to\infty}[m_{Y,n}-Q_{Y,n}/\log2].
\]

이 등식은 실제 벌크 Drude 값이 0인지 아닌지에 관계없이 성립한다. **값이 0이라는 후속 동역학 명제를 증명하지 않는다.**

## CLOSED — V175.3: 나머지 정량화

\(I_{g,n}=\int_0^{1/n}W_g(\eta)\,d\eta\to0\)이며, 실제 열류의 \(m_{2,g}<\infty\)로 \(\int_n^\infty W_g\le3m_{2,g}/(8n^2)\)이다. 전체 오차는 논문 식 (1828)의 명시적 상계로 제한된다. \(I_{g,n}\)의 수렴 속도는 원래 저주파 분포에서 별도 증명되지 않았다.

## CLOSED — V175.4: 운동량 1차 함수공간의 Koopman 고유함수 분류

원래 유한격자의 \(\Psi(q,p)=a(q)+p\cdot b(q)\)에 대해 \(\mathcal L_g\Psi=i\omega\Psi\)이면 \(\omega=0\)에서 상수, \(\omega=\pm\nu\)에서 \(c(P\pm i\nu Q)\), 나머지는 0이다. 운동량 차수별 coefficient comparison, 전역 Killing 식, 기존 V68 quartic rigidity, V69 bond coefficient를 사용한다. 기존 V69 조건부 중심질량 직교에 의해 열류는 이 모든 고유모드에 직교한다. 이것은 **임의의 비다항·고차 운동량 불변량 배제와는 다르다**.

## 독립 검산 및 문서 확인

- `verify_v175.py`: 253개 검사 PASS. 임의의 양의 이산 스펙트럼에 원점 질량 0.23을 명시적으로 주어 Drude-미종결 구조를 검사. 주기 T³·반사 Möbius 격자 N=3,4,5에서 사차 결합의 중심질량 힘 소거와 정확한 ±ν eigenmode 항등식 수치 확인.
- LaTeX 2회 컴파일 후 전체 496쪽. 신규 V175 부록은 494–496쪽.
- 이전 V174 본문(표지를 제외한 492쪽) 중 484쪽 추출 텍스트가 완전히 동일. 변경된 8쪽은 차례 및 참조 페이지 번호 영역 (15–22쪽), 실제 증명 본문의 변경은 없음.
- 신규 494–496쪽 PNG 렌더 검사; 본문 잘림 또는 겹침 확인되지 않음.

## 최종 미종결 연결(정확히 표시)

1. **D_g=0**: \(Q_{Y,n}\to (\log2)m_g\) 또는 \(m_{Y,n}-Q_{Y,n}/\log2\to0\)를 원래 \(g>0\) 동역학에서 증명해야 한다. V175는 그 극한의 존재와 값이 \(D_g\)라는 점을 증명했으나, 0이라는 추가 주장은 증명하지 않는다.
2. **양의 유한 DC**: \(\lim_{\eta\downarrow0}W_g(\eta)\in(0,\infty)\)가 필요하다. V175의 통합 wavelet 에너지 한계만으로 이 점별 극한이 따라오지 않는다.
3. **비선형 Fourier 법칙**: 비균일 국소 Gibbs 초기자료의 \(N^2\) 미시 열류 치환은 여전히 독립 미종결.

종결 판정: V175.1–V175.4 CLOSED (명시된 기존 정리 전제). 총체적인 열전도·수력학 목표는 NOT CLOSED.
