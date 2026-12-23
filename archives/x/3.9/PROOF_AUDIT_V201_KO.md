# V201 엄밀 증명 감사 및 한계 (2026-11-28 KST)

## 기준본
V200 원본 ZIP의 실제 SHA-256 `be9f98d673eef9365ec6a2335d8a5d6cb56b36c24d137adeb4de516f34647614`을 확인하고 직접 추출했다. 원래 Hamiltonian, 종방향 열류 정규화, 두 그래프, V180–V182 Wick 보정 및 V200 정적 정리를 대조했다. 이전 200개 버전의 모든 증명을 독립 재증명한 것은 아니다. 표지 메타데이터 및 신규 input 외 기존 누적 TEX 본문을 변경하지 않는다.

## 신규 국소 정리의 증명 연결
1. V201.1: 연결된 전체 물리 결합 그래프의 사차 bond potential에 대한 음의 기울기 흐름에서 평균 운동량 보존, 합의 방향의 강제 수렴. 합의선에서 0인 다항식에 대한 T의 단사성. 이 보조 흐름을 원래 Hamiltonian의 물리적 시간으로 해석하지 않는다.
2. V201.2: 원래 Liouville L²의 정확한 Hermite rank 투영 두 단계로 Φ_d→Ξ_d→Φ_{d+2}. 모든 물리 edge를 포함한다. 최고차부 P_{d+2}=-6g T P_d. 합의선 소멸과 V201.1로 비종료성. Gaussian 적분에 의해 A_d≥dν²Γ_d 및 Γ_d B_d-A_d²>0. 이전 V181·V182의 d=4,6을 넘어선 모든 유한 짝수 차수의 해석적 증명.
3. V201.3: 실제 규제 변분 문제의 증분 Gram pairing β_r(Ξ_d)=c_W(Γ_d B_d-A_d²)/(A_d+r²Γ_d). 전개 순서 Q, Φ_4, Ξ_4, Φ_6, Ξ_6, ...의 모든 유한 단계에서 r≥0 엄격 감소. 비영 entering pairing으로 Gram 독립성과 새 최적 계수 비영을 함께 귀납.
4. V201.4: 모든 고정 깊이 trial의 국소 Wick 계수 및 Gaussian 조건부 직교로 Gram 합을 국소 위치 다항식 평균으로 환원. 기존 V91–V92/V200.5의 정적 homogeneous local polynomial 비교 사용. 고정 차수의 비영 정수 최고차 계수의 번역 궤도와 Gibbs 유한 블록 조건부 밀도 하한으로 Γ_d 및 Ξ_d의 비상수 계수 분산 하한을 벌크에서도 보존. 공통 벌크에서 엄격한 변분 상한 계층. 정규화 Abel 응답의 양의 r 극한을 먼저 사용하고 r↓0을 나중에 취한다. 유한격자 Drude atom과 벌크 atom을 바로 교환하지 않았다. 보정 깊이 k→∞의 완전성과 잔차 소멸은 미증명.
5. V201.5: 원래 정적 Gibbs positional law의 강한 볼록성 및 정적 보조 gradient diffusion의 정지성. 국소 3차 drift의 L^p bound와 Brownian 최대부등식으로 시간 1 구간 sup의 L^p norm O(p^{3/2}), tail e^{-c h^{2/3}}. Hessian derivative flow는 환경 의존 jump process의 killed kernel로 표현. 양의 pinning kill rate와 D번째 jump까지의 rate bound, ball union bound, Poisson thinning을 결합. h=D^{3/8}, t*=c₀D^{1/4}로 원래 unbounded quartic coefficient를 그대로 사용해 격자독립 stretched exponential static covariance e^{-cD^{1/4}}. 이 과정은 물리적 동역학을 확률적 모델로 바꾸지 않는다. 정적 Helffer–Sjöstrand 방법의 참고문헌과 이 논문에서 새로 유도한 unbounded-rate 추정을 구분한다.
6. V201.6: 위 공분산의 가중합이 격자 크기와 무관하게 유한. V200.4 보간식을 적용해 O(N^-1) freezing. 두 seam edge의 합집합에서도 ball volume ≤2(2R+1)^3, degree ≤8, 양의 pinning 유지. 추가/삭제 bond covariance 합을 전체 사이트로 합산해 O(N²). V200.5 periodic local mean 비교와 Riemann·Poincare를 결합하여 초기 에너지 평균제곱 O(N^-2+N^-3).
7. V201.7: 초기 비균일 Gibbs pressure를 고정 온도 참조에서 exact 보간. 초기 에너지 정리와 V02/V10 homogeneous pressure를 사용하여 thermodynamic entropy density O(N^-1) 식별 및 self-information variance O(V).
8. V201.8: Hamiltonian Liouville volume preservation으로 실제 진화 밀도의 self-information 분포가 시간에 불변. 서로 다른 양의 entropy-density gap Δ의 두 typical density set의 확률·Lebesgue 부피 비교로 TV ≥ 1-C/(VΔ²)-exp(-VΔ/6), 모든 시간에 균일. Fourier PDE가 성립한다고 가정할 경우의 entropy production은 조건부 물리적 해석이며 실제 PDE 수렴을 증명하지 않는다. 전역 full-density TV 수렴은 배제되지만 약한 거시 에너지장 및 블록 수렴은 배제되지 않는다.

## 검산 범위
`verify_v201.py`의 실제 결과: 1,248,597건 PASS. 이 수의 대부분(1,244,216건)은 실제 두 그래프에서 전개한 각 비영 단항식의 동차차수·정수 계수 검사이다. 10건의 전체 계수 inventory 독립 edge/vertex 전개 일치, V181/182 norm 재현, 8차(N=3,4)와 10차(N=3) 순수 운동량 Gaussian Wick norm의 정확한 정수 계산, 유리수 Gram 항등식, 합집합 그래프 ball bound를 별도로 검사했다. 고차 position Gibbs 적분 또는 실제 장시간 역학·수송계수 수치검증은 하지 않았다. 외부 솔버나 Deepnote 실행은 필요하지 않아 사용하지 않았다. 로컬 Python 정수/유리수 연산 및 LaTeX 컴파일을 수행했다.

## 최종 미종결 의무
- G1: D_g=0 NOT CLOSED. 무한 ladder가 모든 보정 함수를 생성한다거나 잔차 개선폭의 합이 m_g라는 사실은 미증명. 실제 벌크 cap의 감소만으로 0을 결론 내릴 수 없다.
- G2: 0<K_g(0+)<∞ NOT CLOSED. 양의 r에 대한 엄격한 상한은 확보했지만 I_g(r)~ℓ/r의 양의 유한 계수와 실제 장시간 감쇠는 미증명. 고정 깊이의 cap이 r→0에서 선형으로 사라진다고 주장하지 않는다.
- G3: 비균일 Gibbs의 N² Fourier 법칙 NOT CLOSED. initial O(N^-1) 식별 및 entropy obstruction만 닫혔다. 진화된 비균일 상태의 구성 법칙과 블록-국소 평형, 거시 에너지 집중·수렴은 미증명.

V201의 모든 국소 CLOSED 표시는 해당 명제 범위에 한정된다. 목표 100%와 실제 달성치는 구분한다. 원래 4툴에서 Gaussian Wick, periodic T³, 반사 seam을 직접 사용하고 solid torus filling을 물리 격자로 오인하지 않았다.
