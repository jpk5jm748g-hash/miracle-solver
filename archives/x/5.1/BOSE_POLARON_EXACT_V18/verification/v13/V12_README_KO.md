# Bose polaron V12 누적본

- 영문 통합 논문 PDF 82쪽, LaTeX 원본, 기존/신규 계산 코드, 공개 측정 자료와 검증 로그를 포함합니다.
- `STATUS.md`: 정확히 증명된 범위 및 남은 일반 다체 증명.
- `verification/v12/TRIMER_LOWER.json`: 신규 정수 구간 인증.
- `verification/v12/ENERGY_GAP.json`: 고정범위 Gaussian 삽입에너지의 유리수 예제.
- `verification/v12/PUBLIC_ATOM_TESTS.csv` 및 JSON: 38개 공개 Ramsey 곡선, 152개 오차 시나리오의 가중 양의 커널 검사.
- `data/CAM.116754_PublicDataSummary.zip`: 2025년 Cambridge CC BY 4.0 공개 측정 데이터 원본. 개별 샷 자료는 아님.
- `RUN_CHECKS.sh`: 현재 파일 해시를 검사하고 V12 신규 코드들을 실행. 삼체 인증은 정수 구간 검사가 크므로 실행 시간이 필요할 수 있습니다. SciPy는 시험 가중치/함수의 제안에만 사용하며 정수·유리수 인증은 독립적입니다.
- `verification/v12/V11_MANIFEST_CHECK.log`: V11 원본 178개 파일 해시 검사. 기존 모든 증명과 계산을 이번에 다시 독립 검증한 것은 아닙니다.

일반 고정범위 상호작용 Bose polaron의 100% 해결은 아직 NOT CLOSED입니다. 신규 정리의 명시된 범위를 전체 문제와 구분하십시오.
