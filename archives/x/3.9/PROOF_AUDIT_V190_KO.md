# V190 국소 증명 전수 감사 — Direct Hamiltonian Thermal Transport

**작성:** 2026-11-19 (KST)  
**저자:** Han Jae Jun, Chungnam National University  
**원형:** 3차원 pinned quartic nearest-neighbor Hamiltonian; \(g,T,\nu,\Omega>0\); 주기 \(T^3\) 및 반사 Möbius 원래 격자.

## 1. CLOSED — 누락된 운동량 하나에서 시작하는 Koopman 고유함수 유일연속성

유한 격자에서 \(F\in D(L)\subset L^2(\mu)\)이고 \(LF=i\omega F\)라고 하자. 어느 한 사이트 \(y\)의 \(p_y\)에 의존하지 않으면 정확한 교환자 \([\partial_{p_y},L]=\partial_{q_y}\) 때문에 \(q_y\)에도 의존하지 않는다. 이때 \(W(q_x-q_y)=\Omega^2(q_x-q_y)+g(q_x-q_y)^3\)가 \(LF-i\omega F\)에 기여하는 \(q_y^3,q_y^2,q_y\) 계수를 비교하면

\[
X_0F=X_1F=X_2F=0,\qquad X_k=\sum_{x\sim y}q_x^k\partial_{p_x}.
\]

직접 계산한 연산자 \(Y_2=[X_2,L]\)는

\[
Y_2=\sum_{x\sim y}(q_x^2\partial_{q_x}-2q_xp_x\partial_{p_x}),
\quad [Y_2,X_k]=(k+2)X_{k+1}.
\]

\(Y_2F=0\)에서 귀납적으로 모든 \(X_kF=0\). 이웃 개수 \(d\le6\)에서 \(k=0,\ldots,d-1\)를 택하면 Vandermonde 행렬이 생긴다. 서로 다른 \(q_x\)의 일반점에서 역행렬이 존재하므로 이웃의 \(\partial_{p_x}F=0\)를 얻고, \([\partial_{p_x},L]=\partial_{q_x}\)에서 위치미분도 소거된다. 원래 그래프는 연결되어 있어 이 절차를 반복하면 \(F\)는 상수다. \(\omega\ne0\)이면 상수는 0이어야 한다.

**핵심 정의역 감사:** 이 과정은 매끄러운 \(F\)를 가정하지 않는다. Gibbs 밀도의 엄밀한 양성과 매끄러움으로 \(F\in L^2_{loc}(dqdp)\), 따라서 Koopman 고유방정식은 분포방정식이다. 모든 미분연산자 교환자는 분포에 작용한다. \(p\)에 대한 시험함수와 적분 후 \(\partial_p F\) 계수는 \(q\)에 관해 국소 \(L^2\)이므로 서로 같은 \(q\)가 되는 영측도 초평면에만 남을 수 없다. Vandermonde 역행렬을 전 공간에 무작정 적용하지 않고, 비충돌 열린 집합에서 적용한 뒤 \(L^2\)로 확장했다.

**결론:** 하나의 운동량을 누락하는 비상수 \(L^2\) 보존량은 없다. 모든 비영주파수 \(L^2\) Koopman 고유함수도 모든 사이트의 운동량에 반드시 의존한다. V189의 '한 층 누락'보다 엄격하게 강한 정리이다.

## 2. CLOSED — 모든 사이트에 대한 엄격한 운동량 조건부분산

\(\mathcal G_y^p=\sigma(q_{all},p_{\ne y})\)에 대해

\[
\Delta_y^p(F)=\|F-\mathbb E(F\mid\mathcal G_y^p)\|_2^2>0
\]

는 모든 비상수 \(F\in\ker L\) 및 모든 사이트 \(y\)에 성립한다. 비영주파수 고유함수에도 같다. 따라서 실제 유한격자 Drude 투영 \(F_0=P_{\ker L}j\)가 영이 아니면 각 사이트에 양의 조건부분산이 있다. 단, 이 부등식은 정성적 **엄격 양수**이며 \(N\)에 균일한 수치적 하한은 얻지 못했다.

유한차원 Koopman 불변부분공간 전체가 하나의 \(p_y\)를 누락한 관측량으로 구성돼 있다면, 유니터리 군의 유한차원 고유기저에 같은 정리를 적용해 그 부분공간은 상수공간에 포함된다.

## 3. CLOSED — 조화 극한의 명시적 경계 사례

\(g=0\)이면 원래 두 격자에서 \(u_{i,a,c}=\sin(2\pi i/N)\)는 종방향 조화 고유모드이다. \(\varpi_N^2=\nu^2+4\Omega^2\sin^2(\pi/N)\), \(F=P_u+i\varpi_NQ_u\)는 \(LF=i\varpi_NF\)를 만족하지만 \(i=0\) 격자층의 모든 운동량·위치를 사용하지 않는다. 따라서 V190 정리에 \(g>0\)이 필수임을 직접 입증했다.

## 4. 독립 검산 및 누적 원장

- `verify_v190.py`에서 외부 좌표 다항식 3계수, 원래 Liouville 교환자, 모든 차수 \(0\le k\le10\), Vandermonde 행렬식, 두 원래 3D 연결격자 \(3\le N\le10\), 조화 한계 고유모드 검산: **19,106 PASS**.
- 독립 검산은 유한 대수·연결성 점검이며 벌크 난제의 시뮬레이션/증명이 아니다.
- 신규 증명 A4 2쪽; 누적 원고 **533쪽**. V189의 PDF 본문 2~531쪽(530쪽) 추출 텍스트 **530/530 일치**.
- \(P_{\ker L_g}j_g=0\)과 \(D_g=0\): **NOT CLOSED**. 유한격자에서 모든 사이트에 의존하는 비상수 보존량까지 배제한 것은 아니다.
- \(\lim_{r\downarrow0}K_g(r)\in(0,\infty)\): **NOT CLOSED**.
- 원래 비평형 국소 Gibbs 초기상태의 \(N^2\) 비선형 Fourier 법칙: **NOT CLOSED**.

**국소 판정:** V190 single-site, all-frequency Koopman unique continuation CLOSED. 전역 세 목표 NOT CLOSED. 개연성·추정·확률적 산란을 증명으로 사용하지 않음.

## 5. 아티팩트 독립 검증

- `pdflatex` 3회 ZIP-only 독립 재컴파일: 533/533쪽 추출 텍스트 일치.
- 새 부록: 532~533쪽. PDF 전체 533쪽 A4 세로.
- 이전 논문 본문: V189의 2~531쪽 총 530쪽 추출 텍스트 일치. 표지만 V190 메타데이터로 변경.
- ZIP에 `SHA256SUMS.txt`, `MANIFEST_V190.json` 포함; CRC, 파일 SHA-256 대조 통과.
