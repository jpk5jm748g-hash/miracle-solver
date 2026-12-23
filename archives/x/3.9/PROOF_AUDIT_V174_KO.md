# Direct Hamiltonian Thermal V174 — 증명 감사 보고서

2026-11-06 (KST) · Han Jae Jun · Chungnam National University

## 원래 물리 모델과 수학적 공간
원본 V173의 3차원 격자 고정 사차 Hamiltonian, 결정론적 Gibbs 흐름, T³ 및 반사 몫(M) 두 그래프를 유지합니다. 유한격자 전류 `j=J/sqrt(N^3)`는 진짜 Gibbs 공간 `L²(mu_Y,N)`에서 시간발전합니다. 벌크의 `j_g`는 V92가 정의한 정규화 전류 스펙트럼 `rho_g`의 순환 Hilbert 공간 `L²(rho_g)`에 있는 벡터 `1`로 표현합니다. 따라서 벌크에서 공간평균 전류를 일반적인 무한격자 국소 `L²(mu_g)` 함수라고 잘못 동일시하지 않습니다.

## V174 신규 CLOSED 명제

**V174.1 — 결정론적 인과 wavelet/힘 항등식.** 임의 양의 유한 전류 스펙트럼 및 실제 원래 유한 Hamiltonian에서

`B_eta = ∫_0^∞(exp(-eta*t)-2*exp(-2*eta*t)) U_t j dt`

`W(eta)=2K(2eta)-K(eta)=3eta ||B_eta||²=3eta g² ||(eta-L)^(-1)(2eta-L)^(-1) F||²`, `F=g^(-1)Lj`를 증명했습니다. 이는 기존 V173 필터를 **실제 인과 시간영역 및 실제 원래 힘의 두 resolvent 노름**으로 구현합니다.

**V174.1의 정확한 완전성 합규칙.** `3∫_0^∞ eta||B_eta||²deta = (ln2)(m-D)`를 V173의 비음수 합규칙에서 재유도합니다. 이것은 `D=0`의 필요충분 조건을 제공하지만 원래 벌크에 대해 그 조건을 검증한 것은 아닙니다.

**V174.2 — 진짜 유한시각 오차 인증.** `S≥ln2/eta`, `z=exp(-eta*S)-exp(-2eta*S)`라 하면 `||B_eta-B_eta,S||≤sqrt(m)*z/eta`. 정확한 두 측면 제곱노름 구간과 signed kernel의 `L¹` norm `1/(2eta)`도 검증했습니다.

**V174.3 — 크기 무관 실제 유한시간 양의 하한.** 기존 V04의 `m2≥a(g)>0`, V05의 `m4≤C4(g)` 및 `m≤m_*`를 사용했습니다. `ell_eta = a(g)^(3/2)/(4eta²a(g)+C4(g))`, `S_eta=max(ln2,[ln(2sqrt(m_*)/(eta ell_eta))]_+)/eta`일 때 원래 모든 `N≥3`, `Y=T,M`에서 `3eta ||B_eta,S_eta||² ≥ 3eta a(g)^3/[4(4eta²a(g)+C4(g))²]>0`. 가정하지 않은 무한시간 혼합성을 사용하지 않았습니다. 이 상계는 `eta→0`에서 소멸하므로 DC 양의 상계를 주지 않습니다.

**V174.4 — 부호를 이용한 유한격자-벌크 전달 개선.** `epsilon(S)=sup_[0,S]|C_Y,N-C_g|`, `S≥ln2/eta`에 대해

`|W_Y,N(eta)-W_g(eta)| ≤ epsilon(S)/(2eta) + 2 m_* [exp(-eta*S)-exp(-2eta*S)]/eta`.

정확한 부호커널 `L¹` norm을 사용해 이전 V173의 `2epsilon/eta`를 `epsilon/(2eta)`로 개선했습니다. V155·V156·V172의 기존 물리 공분산 비교를 전제로 하는 대각선 가합성만 다시 사용했습니다. 새로운 무조건적 장시간 소산을 증명한 것은 아닙니다.

## 검산·보존

- V173 원고 491쪽에서 V174 원고 493쪽으로 증가. V173 본문 2~491쪽 `490/490`의 추출 텍스트 완전 동일. V174 신규 부록은 492~493쪽입니다.
- 새 부록의 492~493쪽을 렌더링해서 수식, 박스, 기호 및 페이지 하단 넘침 여부를 시각 검사했습니다.
- `verify_v174.py`로 SymPy 정확한 승수·부호커널 항등식과 800개의 유한 양의 스펙트럼 예시(양의/영주파 원자 혼합), 15개의 합규칙 예시, 시간영역 절단 및 보수적인 모멘트 경계를 재검산했습니다. 결과 **4,858개 보조 검산 PASS**. 해당 양의 이산 측도는 원래 사차 Hamiltonian의 진짜 무한시간 스펙트럼이라고 주장하지 않습니다.
- 누적 ZIP의 CRC 및 SHA-256 검사 결과는 별도 `MANIFEST_V174.json`, `SHA256_V174.txt`를 참조합니다.

## 전체 물리 판정

- `D_g = rho_g({0})=0` 원래 `g>0` 벌크 Hamiltonian: **NOT CLOSED**. 완전한 wavelet 에너지가 `ln2*m_g`임을 아직 증명하지 못했습니다.
- `lim_(eta→0) W_g(eta)=L∈(0,∞)` 및 동치인 양의 유한 Green–Kubo DC: **NOT CLOSED**.
- 비균일 국소 Gibbs 초기자료에서 `t=N²tau` 열류 치환 및 비선형 Fourier PDE: **NOT CLOSED**.

기존 모멘트·공분산 비교 정리를 전제로 한 새 국소 단계는 CLOSED이며, 이를 무조건적인 장시간 ergodicity/소산 증명으로 확대하지 않습니다.
