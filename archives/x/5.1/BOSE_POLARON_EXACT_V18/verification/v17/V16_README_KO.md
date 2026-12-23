# Bose Polaron EXACT V16

V15의 누적 증명, 원본 수치 인증 코드, 실험 데이터 및 청사진을 보존했습니다. V16에서는 산란길이 고정 Gaussian의 hard-core 극한, 유한체적 상호작용계 고유값·질량 수렴, 이상기체의 hard-sphere 분광 및 삼체 지수 국소화 오차를 추가합니다. 모든 새 결과는 명시된 모형과 극한 순서에서만 성립합니다.

- PDF: BOSE_POLARON_EXACT_V16.pdf
- 소스: BOSE_POLARON_EXACT_V16.tex
- 검증: `bash RUN_CHECKS.sh` (V16 신규 코드, Python 3.13/NumPy); 과거 실행 스크립트 및 로그는 보존.
- `sha256sum -c SHA256SUMS.txt` 로 배포본 무결성 검증.
- V15 청사진은 그대로 보존. 제작·실측 미실행.
- 2025 Cambridge 공식 공개 측정 데이터 보존; 2026 데이터 미확보.
- 전문 외부 솔버가 필요한 계산이 없었으므로 로컬 Python만 실행. Deepnote 미사용.
- 일반 고정범위 상호작용계 난제는 NOT CLOSED. 삼체 실제 고유값 구간은 그대로이며 새 수치는 영역절단 오차임.
