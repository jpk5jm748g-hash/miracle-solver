# V207 증명 감사 — 2026-12-12 KST

## 보존 및 수행
- V206 ZIP 내부 430개 매니페스트 payload SHA-256 전부 일치. V206 통합 PDF 외부 첨부본과 ZIP 내부 본문의 텍스트 588/588쪽 일치. V207 신규 논문 594쪽, 기존 2–588쪽 587/587쪽 텍스트 일치. 원본 V191/V204 불변 PDF 유지. V204 편집 가능 원문과 코드는 미확보 상태 유지.
- V207.1 강볼록 Gibbs LSI + 엔트로피 상대형식 유계 + 공간 지수 가중 Helffer–Sjöstrand 역연산: 비유계 quartic rate에 대한 e^{-alpha D} 정적 감쇠. V201의 stretched exponential을 강화. alpha의 양의 명시적 계산식은 유한 그래프 크기에 의존하지 않는다. 물리적 시간 mixing이 아님.
- V207.2 경계 결합을 끄는 보간으로 국소 평균 및 고정차수 bulk Gram 적분의 유효 오차를 증명. V206 cubature와 결합하면 종료성. 높은 차원 실제 적분 및 bulk graph-core 완전성은 미검증.
- V207.3 score 공분산 Schur complement와 harmonic Gaussian 지배를 결합해 모든 양의 g에 대해 공분산과 전류질량 상하한. 이전 전역 분배함수 하한의 양성을 요구하지 않는다.
- V207.4 원래 Hamiltonian의 harmonic current를 실제 interacting dual test로 사용. L0 j0=0, Lj0=-g F. 이방성 Brascamp–Lieb로 힘의 분산을 제어. 정규화 K(r)의 유한 r 및 V155–156의 공통 bulk limit에 대해 새로운 인증. 고정 r>0일 때만.
- V207.5 평형 canonical 상태의 전체 에너지장: Poincare 4차 순간, 정확 국소 연속방정식 및 시간 정상성으로 E sup H^{-s} 오차 제곱 O(N^{-2}), s>5/2. 일정한 온도에 대해서만 실제 확산 시간극한을 증명.
- V207.6 비균일 상태 전 Fourier 모드 경로오차의 유한 인증 및 수렴 동치. s>3/2의 가중 꼬리를 에너지 보존으로 통제. 실제 비상수 Fourier 법칙 통과는 증명하지 못했다.

## 정확 계산
- V206와 동일한 무차원 매개변수 T=nu^2=Omega^2=1, g=1/1000. N=3,5,9,17 각각 두 그래프와 공통 bulk (총 9 사례). N=17은 4913개 물리 격자점, M double cover는 9826점. 129항 Neumann series와 (6/7)^129의 엄밀한 연산자 꼬리. 정수 walk count 및 Fraction. bulk는 Z^3 정확 조합 수 및 동일 꼬리로 직접 산출, 외삽 아님.
- r=0.1, N=3에서 T=[0.663481780758,0.681338882142], M=[0.722854985040,0.741086438615] 인증 구간 불연속/비중첩. 특정 유한격자·매개변수·양의 regulator의 엄밀한 M>T. DC, 전체 모든 coupling, 무한체적 우열 아님. T 폭 약 80.0% 감소.
- bulk K(0.1)=[0.801246805489,0.820657889465], K(0.01)=[2.851842892140,8.206578894645]. 정규화 응답, SI 실측 아님. r->0 상하한이 각각 발산/0으로 가므로 DC 판정 불능.
- 314개 정확 검산: 20개 harmonic inverse enclosure, 196개 edge weighted form, 96개 force cancellation 및 exact polynomial directional derivative, 2개 interval checks. 위 증명 자체에 대한 형식 증명 솔버 아님. 실제 time trajectory, 일반 고차원 Gibbs 적분, 외부 전문 솔버 실행 미수행. Deepnote 미사용. 단순 정수/유리수 계산은 내부 Python으로 실행.

## 원래 목표의 미종결
G1: bulk Drude 질량 0 미증명 (원점 창의 소멸 균일추정 필요).
G2: 0<K_g(0+)<infinity 미증명 (양의 regulator를 제거하는 동적 추정 필요).
G3: 일정온도 평형 전체 경로는 CLOSED. 비균일 온도분포의 실제 constitutive replacement 및 전체 비선형 Fourier 법칙은 NOT CLOSED.
고정 regulator와 정적 감쇠의 증명을 동적 무한시간 감쇠로 혼동하지 않는다. 전체 난제 완전 증명/해결률 100%로 표기하지 않는다. 장치/회로 설계 문제가 아니므로 청사진을 추가하지 않았다.
