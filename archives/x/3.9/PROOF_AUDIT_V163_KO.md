# V163 — 누적 원문에 대한 최종 연결 증명 감사

**기준:** 2026-11-01 (KST). 물리계: 원래의 유한 3D pinned quartic Hamiltonian (고정 g,T,nu,Omega>0), V162의 원래 열류, 토러스 T^3 및 반사 몫 격자.

## 1. 이전 정리로 이미 종결된 화살표

V92의 유일한 bulk 스펙트럼 rho_g와 Abel Green–Kubo 응답 K_g(eta)를 사용하면,

  D_g = rho_g({0}) = lim_{eta↓0} eta K_g(eta).

따라서 K_g(eta)→L_g∈(0,∞)는 D_g=0 및 kappa_DC=L_g/T²를 즉시 강제한다. **이 연결은 V92에서 이미 닫혔고 V163의 새로운 물리 결과가 아니다.** 즉 원래 세 목표 중 Drude 소멸은 DC 극한이 증명된다면 별도 조건이 아니다.

## 2. V56의 기존 조화 Hodge 장애와 V163의 명시적 검증

원래 V56 Proposition 56 Hodge는 T³의 H¹ 차원이 3, K×S¹의 H¹ 차원이 2이고, gradient 1-cochain이 harmonic 1-cochain과 직교함을 증명한다.

V163.2는 **기존 V56을 재사용**해 주기 격자에서 h_1(x)=N^-3/2, h_2=h_3=0이 div h=0이고 모든 주기적 스칼라 시험함수와 gradient pairing 0임을 명시했다. 추가로 독립인 시간상수 A(평균0, 분산d)를 써서 **보조적인 비교 열류** j^#=j+A h를 정의하면, 정확한 국소 보존식과 모든 gradient-tested energy evolution이 그대로인데 정규화된 winding current에 A가 추가되고 스펙트럼에 d δ_0가 추가되며 Abel 응답에 d/eta가 추가됨을 정확히 증명했다.

이 비교는 원래 quartic Hamiltonian의 새로운 열류나 반례 **아니다**. 따라서 원래 물리계의 D_g>0라는 주장이 아니다. 다만 에너지 PDE와 Fourier-gradient tested replacement만으로 원래 k=0 Drude/DC를 자동 판정하는 논리적 지름길을 막는 정확한 이산 cohomology+positive-spectrum 예제다.

## 3. 원래 최종 연구목표의 독립 연결 2개

**(H) 균일온도 벌크의 고정 g>0 DC 극한:** 원래 rho_g의 K_g(eta)→L_g(T)∈(0,∞)를 확증할 것. 해당 조건은 V92 eq:v92dctarget의 실제 η² 힘-상쇄와 동치이고, 성립하면 V92에서 Drude zero가 따라옴. V159/V160은 필요한 시간 평균의 동치만 증명함. 원래 Hamiltonian에서 L_g의 존재와 양수값은 **NOT CLOSED**.

**(NE) 비균일 국소 Gibbs 유도의 N² 에너지장 식별 및 전류 치환:** V92 eq:v92replacement에서 원래 고정 g>0 local-Gibbs evolving law에 대한 3D Fourier current replacement와 에너지-field identification을 증명할 것. V40은 **균일온도 정상 Gibbs** 에너지장의 N² 집중만 증명하며, V152는 정확한 local Gibbs 재시작이 불가능함을 보여줌. 실제 비평형 replacement는 **NOT CLOSED**.

V163.3은 (H)+(NE) → Drude zero + strictly positive finite DC + nonlinear 3D Fourier PDE를 원래 약보존식으로부터 증명했다. 이것은 **조건부 증명으로 CLOSED**지만 (H) 또는 (NE)의 동역학적 전제를 증명했다고 주장하는 것은 아니다.

### "하나의 연결고리"라는 표현의 엄밀한 의미

V152는 위 두 화살표를 하나의 'nonstationary local current-memory closure' 연구 메커니즘으로 통칭했다. 그러나 V56의 Hodge 직교성 때문에 비평형 gradient-only weak law만으로 영주파수 winding-current의 DC 극한을 유도할 수 없다. **하나의 과제명으로 합치는 것은 가능하지만, 현재 증명만으로 두 독립 수학적 조건 중 하나를 삭제하는 것은 불가능하다.**

## 4. 독립 검산 및 원본 보존

- `verify_v163.py`의 유한 격자 gradient telescoping 및 임의 원자 스펙트럼 Abel 증분: 21/21 대수/예제 검사 통과. 이 수치 검사는 원래 비선형 장시간 동역학의 증명과 전혀 다르다.
- V162 원래 PDF 466쪽과 V163 통합 PDF 첫 466쪽의 페이지별 추출 텍스트: **466/466 완전 일치**, 뒤에 2쪽 추가하여 468쪽.
- LaTeX 3회 이상 재컴파일, 미정의 참조 없음. 신규 2쪽 페이지 렌더 확인.
- 이전 역사적 모든 수학적 본문, 가정, 수치, 그림, 기호 및 기존 결론은 그대로 유지.

**최종:** (V92→Drude), (V56 Hodge), (V163의 보조 스펙트럼 반례), (V163.3 조건부 종결 정리) **CLOSED**. 원래 (H)와 (NE)가 고정 g>0에서 실제 성립한다는 최종 완전증명 **NOT CLOSED**.
