# Direct Hamiltonian Thermal V173 — 국소 증명 감사 기록

**2026-11-06 (KST)** · Author: Han Jae Jun · Chungnam National University

## 원본 보존 및 실제 모형

원래 사차 Hamiltonian은

\[
H_{Y,N,g}=\frac12\sum_xp_x^2+\frac{\nu^2}2\sum_xq_x^2+\sum_{\langle x,y\rangle\in E_Y}\left[\frac{\Omega^2}2(q_y-q_x)^2+\frac g4(q_y-q_x)^4\right],
\]

이며, 원래의 T³ 주기/반사 몫 그래프와 시간발전, Gibbs 평형 및 열류를 변경하지 않았다. V92의 정규화된 벌크 양의 유한 전류 스펙트럼 \(\rho_g\), \(K_g(\eta)=\int\eta/(\eta^2+\omega^2)\,d\rho_g\)를 그대로 쓴다. 본 증명에서 임의 양의 측도에 대한 보편 항등식과 원래 동역학에 대한 부분 결과는 엄격히 구분한다.

## V173 신규 정리: 정확한 증명과 의존관계

### V173.1 — 양의 Drude 제거 필터: CLOSED

\[
W_\rho(\eta)=2K_\rho(2\eta)-K_\rho(\eta)=\int \frac{3\eta\omega^2}{(\eta^2+\omega^2)(4\eta^2+\omega^2)}\,d\rho\ge0.
\]

각 주파수에서 분자에 \(\omega^2\)가 있어 \(\omega=0\) 원자에 대한 필터 기여가 정확히 0이다. \(x=\omega^2/\eta^2\)로 놓아 미분하면 커널의 최대는 \(x=2\)이고, \(0\le W_\rho(\eta)\le \rho(\mathbb R\setminus\{0\})/(3\eta)\)이다. 실제 고정 g>0 Hamiltonian에 적용되는 물리량이다.

### V173.2 — 양의 dyadic 재구성 및 Drude 합규칙: CLOSED

\(F(\eta)=\eta K_\rho(\eta)\)라 정의하면 \(F(2\eta)-F(\eta)=\eta W_\rho(\eta)\ge0\)이며 \(F(0+)=D=\rho(\{0\})\). 망원급수로

\[
K_\rho(\eta)=\frac D\eta+\sum_{n=1}^\infty 2^{-n}W_\rho(\eta/2^n).
\]

주파수별 원시함수 \(\tfrac12\log[(4\eta^2+\omega^2)/(\eta^2+\omega^2)]\)와 Tonelli 정리에서

\[
\int_0^\infty W_\rho(\eta)\,d\eta=(\log2)\bigl[\rho(\mathbb R)-\rho(\{0\})\bigr]
\]

를 얻는다. 따라서 **\(0<\lim_{\eta\downarrow0}K_\rho(\eta)=L<\infty\)** 와 **\(D=0\) 및 \(W_\rho(\eta)\to L\)**은 동치이다. 이 동치는 실제 물리계에서 해당 극한이 성립했다는 선언이 아니다.

### V173.3 — 원래 물리 힘-열류 항등식과 양의 유한 조절자 하한: CLOSED FROM V04/V05/V81/V92

원래의 \(g^2A_G(\eta)=\eta m-\eta^2K(\eta)\)에서

\[
W_g(\eta)=\frac{g^2}{\eta^2}\left[A_{G,g}(\eta)-\tfrac12A_{G,g}(2\eta)\right]\ge0.
\]

양의 측도에 Jensen 부등식을 적용하여

\[
W_\rho(\eta)\ge\frac{3\eta m_2^3}{(4\eta^2m_2+m_4)^2}
\]

를 증명했다. 원래 V04의 \(m_2\ge a(g)=54g^2T^2/R_*(g)^2>0\), V05의 \(m_4\le\mathscr C_4(g)\)를 대입해 양쪽 실제 격자 및 벌크에서 \(W_g(\eta)\ge3\eta a(g)^3/[4\eta^2a(g)+\mathscr C_4(g)]^2>0\)를 얻는다. 하한은 \(\eta\downarrow0\)에서 0으로 가므로 **DC 양의 하한 증명과 혼동하지 않는다**.

### V173.4 — 기존 V172 대각선에 대한 두-조절자 전달: CLOSED FROM V155/V156/V172

\(\eta_k=1/k\), \(N_{T,k}=\lceil k(\log k)^{2+\varepsilon}\rceil\), \(N_{M,k}=\lceil k^3(\log k)^{3+\varepsilon}\rceil\), \(S_k=bk\log k\) (\(b>2\))로 둔다. 기존 실제 물리 공분산 전달 오차를 \(\epsilon_{Y,k}\)라고 쓰면

\[
|W_{Y,N_{Y,k}}(1/k)-W_g(1/k)|\le2k\epsilon_{Y,k}+2m_*k^{1-b}+2m_*k^{1-2b}.
\]

기존 V155/V156의 실제 흐름 비교 상계로 우변 절댓값의 k-급수는 수렴한다. 양의 필터 커널은 모든 \(\omega\ne0\)에서 로그 스케일 도함수가 [-3,1] 사이이므로 \(1/k\) 대각선 극한과 연속 \(\eta\downarrow0\) 극한도 동치이다. 따라서 \(D_g=0\) 및 실제 유한체 \(W_{Y,N_{Y,k}}(1/k)\to L>0\)는 원래 벌크 DC \(L>0\)의 필요충분 판정이다.

## 현재 확정된 정확한 미종결 연결

1. **DC-1 (NOT CLOSED)**: 실제 원래 고정 \(g>0\) 벌크 Hamiltonian에서 \(D_g=\rho_g(\{0\})=0\) 증명. 필터의 존재·정적 모멘트·비영 주파수의 엄격한 양수만으로 이 원자 질량은 제거되지 않는다.
2. **DC-2 (NOT CLOSED)**: 실제 원래 고정 \(g>0\) 벌크에서 \(\lim_{\eta\downarrow0}W_g(\eta)=L\in(0,\infty)\) 증명. V173.3의 유한-조절자 하한은 \(O(\eta)\)이므로 양의 DC 하한을 주지 않는다.
3. **Fourier-3 (NOT CLOSED)**: 비균일 국소 Gibbs 초기자료에 대한 \(t=N^2\tau\) 열류 치환과 비선형 PDE 수렴. DC 두 조건이 달성되어도 별개의 증명이 필요하다.

## 보조 계산 범위

`verify_v173.py`는 SymPy 기호 항등식, 유한 양의 이산 측도(0-원자 포함), 양의 dyadic 급수, Jensen 하한, 부분 적분 합규칙 및 연속 Gaussian 분포에서 **5,663개 보조 검산**을 실행해 PASS를 보고한다. 무한시간 실제 \(g>0\) Hamiltonian의 저주파 스펙트럼을 계산하거나 증명한 검사는 **아니다**.

## 원본·컴파일 보존 검사

V172 PDF 488쪽 → V173 PDF 491쪽. 기존 2~488쪽의 텍스트 **487/487 완전 동일**, 표지는 V173으로 변경. V173 신규 증명 부록은 489~491쪽(3쪽). 원본 ZIP 294개 중 누적 메인 소스/PDF 2개만 갱신하며 그 외 항목은 byte-identical로 보존. 파일별 SHA-256, ZIP CRC 및 소스 보존 명세는 별도 기록을 따른다.

**최종 판정**: 새로운 Drude 제거 필터의 동등성, 합규칙 및 물리 힘 결합은 CLOSED. 하지만 진짜 물리 DC 및 비선형 Fourier 전체 종결은 NOT CLOSED.
