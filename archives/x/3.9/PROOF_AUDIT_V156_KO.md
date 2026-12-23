# V156 — 반사 격자 임계 경계층·Abel 연결의 엄밀 검산

**2026-11-01 (KST) · Han Jae Jun · Chungnam National University**

## 0. 동일한 원래 물리계와 기존 성과 검색

V155의 실제 3차원 pinned nearest-neighbour quartic Hamiltonian, 원래 Gibbs 측도, 원래 longitudinal energy current, 실제 주기 `T³` 및 반사 `K×S¹` 그래프를 바꾸지 않았다. 확률적 충돌, 열저장고, 감쇠항 또는 장시간 시간혼합을 새 가정으로 도입하지 않았다.

V19/V25/V40에 `g→0` 약결합 열류 지속성과 O(g^-1) 조절자 응답 하한이 이미 있으므로 이들을 신규 결과로 중복하지 않았다. V155에서는 반사 격자 strip 두께 `N/sqrt(u_N)`에 대응하는 오차가 `O(u_N^-1/2)`였고, 주기 격자만 임계 `B=2`의 비정규화 Abel 비교를 확보했다. V148–V149의 반사 격자 비정규화 Abel 비교는 `eta=N^-p`, `p<1/2`였다.

**재사용하는 기존 정리**: V154.2(실제 두 열류의 공간원뿔), V154.3(동일좌표 접합이음매 비교), V148(두-strip 분해와 restricted-current 분산), V155(주기 격자 `O_k(N^-k)` 비교), V92(유일한 양의 벌크 스펙트럼). 앞선 모든 원장에 대한 새로운 전면 재증명이라고 주장하지 않는다.

## 1. 원래 이음매의 정확한 지수 최적화

`L=log N`, `R=N/(Lu)`, `u→∞`, `u=o(N/L)`로 두고 원래 V154 common-space envelope를 쓰면, 이음매까지 거리 `d>=ell/2`인 열류 쌍의 오차는

```
C_h N^{p_h}(1+R)L^{p_h} exp(C_h R sqrt(L) - c_h d/sqrt(L))
 + C_h N^{-h}.
```

V155의 `ell=N/sqrt(u)` 대신 임의의 고정 `h>=30`에 대한 기존 상수 `C_h,c_h,p_h,K_h`로

```
A >= max(4C_h/c_h, 2(p_h+60)/c_h, 4K_h, 1)
ell = ceil(A (N/u + L^(3/2)))
```

를 선택했다. 그러면 지수의 비다항 부분에 대해

```
C_h N/(u sqrt L) - c_h ell/(2 sqrt L)
 <= (C_h - A c_h/2) N/(u sqrt L) - (A c_h/2)L
 <= -(p_h+60)L.
```

따라서 임의의 최대 O(N^6) 열류 쌍을 합해도 오차는 `O(N^-10)`이다. 거리로 버린 쌍의 공간원뿔은 `K_h(L+N/(u sqrt L))`이고, 새로운 `ell`은 이보다 결국 더 크다. 실제 V148 두-strip의 근접 경계 기여는 stationarity 및 `||J_B||_2²<=c_+(g)|B|`에 의하여 `O(ell/N)`이다. `u→∞`에 따라 `ell/N→0`이므로 strip 기하학 자체도 적법하다.

**새 결과, 원래 유한 Hamiltonian에 대해 기존 원뿔·이음매 정리로부터**:

```
sup_{|t|<=N/(Lu)} |C_{M,N}(t)-C_g(t)|
  <= C [1/u + L^(3/2)/N].
```

특히 `u=loglog(N+e^e)`이면 이전 `O((loglog N)^-1/2)`가 `O((loglog N)^-1)`로 개선된다. 이 문장은 상관함수 **비교**이지 `C_g(t)→0`이 아니다.

## 2. 정규화 Abel 비교 속도

`lambda→∞`, `lambda=o(N/L)`과 필요한 단조성을 가정하여

```
u = lambda/(2 log lambda)
eta = lambda L/N
R = N/(Lu) = 2N log lambda/(L lambda)
eta R = 2 log lambda.
```

정확한 원래 양의 Abel 필터 분할을 적용하면

```
|eta K_{M,N}(eta) - eta K_g(eta)|
 <= C[2 log(lambda)/lambda + L^(3/2)/N] + 2c_+(g) lambda^-2.
```

이는 물리적 `D_g`에 대한 **유한계 비교 오차**만 개선한다. `eta K_g(eta)-D_g`는 별도의 비정량 원점 스펙트럼 잔차이며 크기 상계를 새로 주장하지 않는다.

## 3. 비정규화 Abel의 p=1/2 로그 임계 연결

임의 고정 `epsilon>0`에 대해

```
eta=N^-1/2 L^(1+epsilon)
R=2L/eta=2 sqrt(N)L^-epsilon
u=eta N/(2L²)=sqrt(N)L^(epsilon-1)/2.
```

이 `u`와 `R`은 결국 증가하며 `u→∞`, `u=o(N/L)`, `R→∞`가 성립한다. 따라서 V156.2와 기존 Abel 분할에 의해

```
|K_{M,N}(eta)-K_g(eta)|
 <= (C/eta)[1/u + L^(3/2)/N] + 2c_+(g)e^(-eta R)/eta
 <= C[2L²/(N eta²)+L^(3/2)/(N eta)] + 2c_+(g)N^-2/eta
 = O(L^(-2epsilon)) + O(N^-1/2 L^(1/2-epsilon))
   + O(N^-3/2 L^(-1-epsilon))
 = O(L^(-2epsilon)).
```

이로써 `p=1/2`에 로그 보정 `L^(1+epsilon)`을 붙인 **반사 격자 절대 finite-to-bulk Abel 비교**가 확보된다. 주기 격자의 더 강한 기존 결과를 반사 격자에 잘못 복사하지 않았다.

일반적 `eta_N→0`에서는 `eta_N sqrt(N)/log N→∞`와 `u_N,R_N` 단조성을 명시해야 하며, 그 아래에 동일한 소멸 상계가 성립한다.

## 4. 독립 검증과 실패의 정확한 위치

- `verify_v156.py`는 지수 대수, strip 분율, 정규화 Abel 시계, 임계 `p=1/2`의 로그 거듭제곱을 **14개 기호/표본 상수 검사**로 검산한다. 이는 완전한 혼합 정리나 원래 미시 Hamiltonian 수치 시뮬레이션이 아니다.
- 원래 V155 TeX의 수학 본문과 모든 개별 V120–V155 부록 및 계산 코드를 바이트 단위로 보존하고, V156 부록을 끝에 추가했다. 구버전 완성 PDF·전체 소스·SHA/manifest만 SLIM ZIP에서 교체했다.
- 원래 논문에서 계승된 PDF 하이퍼링크 중 theorem anchor 중복 경고가 일부 존재하지만 **V156의 신규 참조는 세 번 컴파일 후 해소**되었고 신규 페이지를 직접 렌더링하여 검사했다. 이전 섹션을 임의로 재번호매김하지 않았다.

**CLOSED (명시적 기존 V154/V155 공간추정의 결과로서)**: 최적 반사 경계층 상계, 개선된 정규화 Abel 비교, 비정규화 Abel `p=1/2` 로그 임계 연결.

**NOT CLOSED**: (i) 고정된 물리적 `g>0`에서 `D_g=rho_g({0})=0`, (ii) `0<lim_{eta→0}K_g(eta)<∞`, (iii) 원래 비균일 온도장에서 `N²` 시간의 비선형 3차원 Fourier 방정식. 실패 이유는 **벌크 `K_g` 값/시간혼합의 부재**이지 더 이상의 유한계 비교 오차가 아니다.
