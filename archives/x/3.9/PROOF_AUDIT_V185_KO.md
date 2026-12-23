# Direct Hamiltonian Thermal V185 — 엄밀 국소 증명 감사

2026-11-16 · KST · Han Jae Jun · Chungnam National University

## 원본과 정확한 선행 정리

- **원본:** `DIRECT_HAMILTONIAN_THERMAL_V184_SLIM_CUMULATIVE_20261112.zip`.
- **물리계:** 3차원 주기 T³ 및 반사 M 몫의 *원래* 사차 Hamiltonian. `g,T,nu,Omega>0`, 정규화 실제 열류 `j=J/sqrt(N³)`. 열욕/잡음/산란율 없음.
- **재사용:** V05의 모든 정수 k에 대한 원래 열류 Liouville 모멘트의 **명시적** 상계; V67의 기존 Gevrey-2 정리(중복 신규성 주장 금지); V155/V156의 벌크 전달; V179의 양의 조절자 변분값; V184의 정확한 최적해와 임의 정수 m에 대한 Gauss 구적 잔차 상계.
- **이전 V60~V62:** 독립된 유한진폭 impulse/상관함수 readout 정리가 이미 있다. V185는 그 정리를 새로운 것으로 주장하지 않고, V184의 직접 Liouville 최적 보정함수에 **차수가 증가하는** Gauss 규칙을 적용한다.

## V185.1 — CLOSED: factorial-form 계수 경계

V05의 `d_k=2k+4`, `W_k=sqrt((4k+7)!!) tau^(2k+4)`, `L_k=F_g A_pot^(k-1) 2^(k-2)(k+1)!`를 사용한다. graph-ball 상계 `B_s<=6^(s+1)`와 V05의 홀짝 분기 모두에 적용되는 공통 대수 부등식:

```
||L^k j||_2 <= 6^(k+2) P_g (2k+4) F_g A_pot^(k-1)
               * 2^(k-2) (k+1)! (12k)^(k+2) tau^(2k+4)
            <= 7776 F_g P_g tau^4 [2304 e A_pot tau^2]^k (k!)^2
            <= A_185 B_185^k (k!)^2.
```

여기서 `B_185=6912 A_pot tau²`, `A_185=max(sqrt(m_*),7776F_gP_g tau⁴)`, `P_g=max(1,sqrt(T/nu²+T))`. `k=0`에는 원래 Gibbs 분산 상계가 적용된다. **Gevrey-2 정칙성 자체는 V67 선행 결과**이며 이번에는 factorial 형태의 상수와 구적 응용이 새롭다.

## V185.2 — CLOSED: 차수가 증가하는 실제 흐름 Gauss 적분

설정은 `N=n⁴`, `r=1/n`, `m=ceil(2 log n)`, `Delta=1/[8(B_185+1)m]`, `S=Delta ceil(6n log n/Delta)`이다. V184의 양의 정확한 손실식:

`0 <= R_r(Psi)-rK_N(r) <= E_m²`.

V185.1에서 임의 k에 대해 `C_k <= A_185 B_185^k(k!)²`. 합성 미분상수 `M_k(r) <= A_185(B_185+r)^k(k!)²`이고 `D=B_185+1`. 따라서

```
E_m <= (C_1/r+C_0) exp(-rS)
       + (4 A_185/r) (D Delta)^(2m) (2m)! [D(2m+1)²+r].
```

`2m D Delta=1/4`, `(2m)!<=(2m)^(2m)`, `exp(-rS)<=n^-6`, `16^-m <= n^(-2 log 16)` 및 `2 log 16>5`를 적용하면

`E_m = O(n^-4(1+log n)²)`, 따라서 **손실 차이**는 `O(n^-8(1+log n)^4)`이다.

고유한 실제 `U_{±t}j` 평가 지점 수는 `2mJ <= 96D n m² log n+2m = O(n(log n)^3)`이다. 이는 전체 `n^12`개 자유도에 대한 수치흐름 연산량 상계가 아니다. V155/V156으로부터 `rK_N(r)->D_g`; 이번 근사오차도 0으로 가므로 `R_r(Psi)->D_g`. **D_g=0을 증명한 것은 아니다.**

## V185.3 — CLOSED: 정확한 정방향 전용 시간역전 변환

`Theta f(q,p)=f(q,-p)`, `Theta U_t = U_-t Theta`, `Theta j=-j`를 사용하면

`(U_t-U_-t)j = 2 P_even U_t j`

및

`Psi*_r = -integral_0^infty exp(-rt) P_even U_t j dt`.

따라서 뒤로 적분할 필요 없이, 원래 위상점과 반전 운동량 위상점을 각각 정방향 적분해 정확한 보정함수를 평가할 수 있다. **두 초기조건은 여전히 구별되므로 표본 수 절반으로 감소한다는 주장은 하지 않는다.**

## 국소 미종결 연결

1. `D_g=lim_{n->infty} n^-1 K_{Y,n⁴}(1/n)=0`은 **NOT CLOSED**. V185의 소멸식은 `R_r(Psi)-rK_N(r)`에만 적용된다.
2. `0<lim_{eta->0}K_g(eta)<infty`의 양의 유한 DC 극한은 **NOT CLOSED**.
3. 비균일 국소 Gibbs 데이터에서 시간 `N² tau`에 성립하는 3D 비선형 Fourier 열류 치환은 **NOT CLOSED**.

마지막 종결에 필요한 것은 실제 비선형 Hamiltonian의 영주파수 불변 열류 성분에 대한 새로운 **동역학적 소거**이다. 고정 시간 모멘트/수치 표본의 정확성만으로 이 값이 0이라는 결론은 나오지 않는다.

## 검산 항목

- `verify_v185.py`는 V05에서 factorial bound로의 상수 부등식, 모든 구적 차수의 오차 대수, 조절자-시점 격자 및 시간역전 등식을 독립 검산한다.
- 두 경계에서의 임의 크기 사용 가능성은 V05의 기존 **엄밀 정리**에 의존한다. 검증 코드의 수치 실험이 전역 동역학/혼합성을 증명하지는 않는다.
- A4 전체 PDF에 대해 기존 V184 본문의 페이지별 추출 텍스트 보존을 검사한다.
- ZIP 자체로 LaTeX 전체를 3회 재컴파일하고 새로 생성된 결과의 페이지별 텍스트를 대조한다.
