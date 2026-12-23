# V196 — 실제 3차원 사차 Hamiltonian의 전체 운동량 적외선 기억항 증명 감사

**KST:** 2026-11-24  
**저자:** Han Jae Jun · Chungnam National University  
**판정 범위:** 신규 V196.1–V196.4는 해당 정리의 명시된 가정 하에서 CLOSED. 원래 열류의 Drude/DC/Fourier 종결은 NOT CLOSED.

## I. 고정한 실제 물리모형

Hamiltonian 및 Gibbs 법칙:

\[
H=\tfrac12\sum_xp_x^2+\tfrac{\nu^2}{2}\sum_xq_x^2
+\sum_{(x,z)}\{\tfrac{\Omega^2}{2}(q_z-q_x)^2+\tfrac g4(q_z-q_x)^4\},
\quad \mu\propto e^{-H/T}dq\,dp.
\]

두 기존 그래프 `Y=T,M`, 전체 결합 `3N^3`, 각 점의 차수 6, `N>=3`, `g,nu,Omega,T>0`을 그대로 유지. 외부 확률충돌, 비가역 연산자, 평균장 가정은 사용하지 않는다.

## II. V196.1 — 전방향 정적 두 상계

실제 Gibbs 위치법칙은 `∇²U >= nu² I`. Brascamp–Lieb에 의해 임의의 `||a||=1`에 대해 `E(a·q)² <= T/nu²`, 임의 결합의 `E(q_z-q_x)² <= 2T/nu²`이다. Gaussian 운동량 주변분포로 `E(a·p)²=T`.

적분부분적분으로 `E(a·∇U)²=T E[aᵀ Hess U a]`. 실제 6-정규 그래프에 대해 `Σ_edges (a_z-a_x)²<=12||a||²`이므로

`T nu² <= ||L(a·p)||² <= T h_g`,
`h_g=nu²+12Omega²+72gT/nu²`.

이 계산은 **평균 Hessian** 상계이다. 임의 좌표에서 `Hess U <= h_g I`라는 잘못된 점별 상계는 주장하지 않는다.

## III. V196.2 — 진짜 운동량 영주파수 질량

각 `P_a=a·p=L(a·q)`는 위치좌표 관측량의 Liouville 미분이다. 따라서 참 Koopman 주파수 측도에서 `d rho_{P_a}(omega)=omega² d rho_{Q_a}(omega)` (정확한 측도 항등식). 이것으로

`rho_{P_a}([-epsilon,epsilon]) <= epsilon² T/nu²`.

또한

`rT/(r²+h_g) <= <P_a,(r-L)^(-1)P_a> <= rT/nu²`.

상계는 Coboundary와 BL, 하계는 양의 주파수 측도에서의 Cauchy–Schwarz 및 제2주파수 모멘트 `<=T h_g`로 증명한다. 모든 `N,Y,a`에 상수 동일. 임의 `a_N`의 약한 측도 극한에도 원점 원자 0. 이는 **운동량 측도**에 관한 결론이며 원래 순환열류의 벌크 Drude 결론과 구별한다.

## IV. V196.3 — 완전한 무정칙화 행렬 Mori–Schur 정리

`P_m`을 `span{p_x}`의 Gibbs 직교사영, `Q_m=1-P_m`, `C=Q_m L P_m`, `D=Q_m L Q_m`로 둔다. 각 `p_x in D(L)`이므로 `P_mL`, `LP_m`는 유계 유한랭크이며 `L-P_mL-LP_m`는 반자기수반이다. 따라서 `D`는 자연영역에서 반자기수반. 무정칙화 `D`는 임의의 가정이 아니라 원래 Koopman에서 도출한다.

`e_x=p_x/sqrt(T)`는 직교정규 기저. 진짜 운동량에 대해 `P_m L P_m=0`. 정확한 블록 Schur 보충 및 운동량 반전의 짝/홀 직교로

`P_m(r-L)^(-1)P_m=(rI+Sigma(r))^(-1)`,
`Sigma(r)=C*(r-D)^(-1)C = r C*(r²-D²)^(-1)C`.

후자는 실대칭 양의 행렬. 위치 스펙트럼 Gram `S_r(x,z)=<q_x,(-L²)/(r²-L²)q_z>`를 정의하면

`Sigma(r)=T/r S_r^(-1)-rI`,
`(nu²-r²)I <= r Sigma(r) <= h_g I`.

따라서 `0<r<=nu/sqrt(2)`에서 `(nu²/(2r))I<=Sigma(r)<=h_g/r I`. 이는 **정확한 무정칙화 전체 운동량 기억함수**이며 V195의 유계 정칙화 한 사이트 기억함수와 별개다.

고정된 유한 `N`에서 `S_r -> S_0=< (1-P_ker L)q_x,(1-P_ker L)q_z>`이고 `T/h_g I<=S_0<=T/nu² I`, `rSigma(r)-> T S_0^(-1)`. **이 마지막 수렴의 속도가 N-균일**하다고 주장하거나 극한 순서를 교환하지 않는다.

## V. V196.4 — 원래 순환열류의 정확한 동역학적 분리

시공간 전체 역전 `I:(q,p) ->(-q,-p)`은 원래 Hamiltonian의 정준변환이며 참 Koopman 흐름과 교환한다. 원래 열류 `j=-(1/(2sqrt V))Σ_x (p_x+p_Sx)W(q_Sx-q_x)`는 이 변환 아래 **짝**, 모든 `p_x`는 **홀**이다. 따라서

`<j,U_t(a·p)>=0` for all `t`,
`<j,(r-L)^(-1)(a·p)>=0`,
`P_m U_t j=0`.

이 사실은 순간 격자대칭이 아니라 모든 시간의 실제 Hamiltonian 관계이다. *따라서 이번에 증명한 1/r 운동량 기억 강성을 j의 영주파수 기억 강성으로 옮기는 전이는 성립하지 않는다.*

## VI. 검산과 재현성의 범위

`verify_v196.py`의 **12,256건 독립 검산 PASS**: 진짜 3차원 주기 및 반전 접합의 3V 결합/차수6/그래프 Laplacian, 실제 사차 Hessian의 직접 미분, 정준 동시반전 및 Verlet 흐름 대칭, 완전히 풀리는 조화 benchmark의 행렬 Mori/Gram 항등식, 일반 반자기수반 유한 행렬의 시간반전 블록 Schur와 양의 기억행렬. `g>0`의 장시간 열류 혼합성이나 벌크 Drude 0을 수치로 증명했다는 주장이 아니다.

본 수학적 증명의 무한차원 핵심은 위 Gibbs 공분산 부등식, Liouville 도메인, 스펙트럼 정리 및 유계 유한랭크 교란 항등식에 있으며, 수치 계산은 독립 대조일 뿐이다.

## VII. 신규 원고 증명·페이지·최종 판정

- 누적 전체 A4 **547쪽**. 신규 부록 **3쪽(545–547)**.
- 이전 V195의 표지 제외 기존 **543/543쪽 텍스트 완전 일치**.
- 원래 V191의 편집 불가능한 2쪽 부록은 기존과 동일하게 PDF 임베드 유지.
- 독립 ZIP 재컴파일/CRC/SHA-256 세부 결과는 `BUILD_NOTES_V196.md`, `V196_REPRODUCIBILITY.json`, `MANIFEST_V196.json`에 기재.

**CLOSED:** V196.1–V196.4 정확한 국소 정리, 전체 운동량 부문 무정칙화 적외선 기억 및 순환열류와의 동역학적 분리.

**NOT CLOSED:** 전역 순환열류의 `D_g=rho_g({0})=0`, 엄격히 양의 유한 벌크 Green–Kubo DC, 비균질 초기상태의 진정한 `N²` nonlinear Fourier 극한.
