from pathlib import Path
import json,zipfile,hashlib,collections
from datetime import datetime
from zoneinfo import ZoneInfo
root=Path(__file__).resolve().parent
stat=json.loads((root/'structure_validation_summary.json').read_text())
reg=json.loads((root/'regression_02.json').read_text())
cat=json.loads((root/'added_reference_catalog.json').read_text())
now=datetime.now(ZoneInfo('Asia/Seoul')).strftime('%Y-%m-%d %H:%M (KST)')
assert stat['audit_pass'] and len(reg)==27 and all(x['status']=='PASS' for x in reg)
provenance=collections.Counter(d['source'] for d in cat)
reference_groups=collections.Counter(d['group'] for d in cat)

report=f'''# R54 — 내용·형식 통합 전수감사 및 문헌 확장 결과

- 완료 시각: {now}
- 최종 단일 논문: `UNCERTAINTY_R54_CUMULATIVE.tex` + 동명의 PDF
- 저자: **Mr.K**
- 편집 기준: 사용자 제공 R53 누적 ZIP과 제공된 장치 개념 JPEG 원본
- 범위 제한: **원본 전체 소스 구조와 편집 무결성 검사**를 수행하였으며, 284개 증명을 각각 새로운 독립 증명으로 재검토·승인했다는 의미는 아니다.

## 1. 내용 누적 보존 / 실제 확인 사항

1. R53 본문에서 R54가 추가한 편집 문구, 인용문, 그림 호출, 150개 서지 및 메타데이터만 제거한 뒤 재대조한 결과, **원본 R53 LaTeX 본문과 바이트 단위 일치: PASS**.
2. R38~R53 총 16개 분리 수학 섹션 역시 R54 신규 인용 단락 제거 후 **원본 바이트 단위 일치: PASS**. 원본 정리의 가정, 수식, 증명 및 수치 매개변수 삭제 없음.
3. 이력의 Gaussian–T³–solid torus–Möbius 네 도구 유지. 실험 결과를 새로 꾸며내거나 가상의 Maxwell 해를 도입하지 않음.
4. 수학·증명 환경 수: **정리 {stat['proof_environments_R54']['theorem']}, 보조정리 {stat['proof_environments_R54']['lemma']}, 명제 {stat['proof_environments_R54']['proposition']}, 따름정리 {stat['proof_environments_R54']['corollary']}, 증명 {stat['proof_environments_R54']['proof']}개**. R53 원본과 정확히 같은 개수.
5. 최신의 중요한 R53 논리 측정 인증 정리 검산: 64개 논리 신드롬에 대해 결합 label/poststate 귀환 확률 $q_s$의 제어가 필요하며, 충분조건

   $$\\forall s\\in\\{{1,\\dots,64\\}},\qquad q_s\\geq 0.99999960937503814697265625\quad\\Longrightarrow\quad\\|\\mathcal I-\\mathcal I_0\\|_\\diamond\\le 0.01.$$ 

   이 전칭 결론은 **지정된 64차원 논리 입력 코드에 한정**된다. 실제 실물에서 $q_s$가 측정된 것은 아니다.
6. 실제 전체 물리 입력으로 확대하려면 독립적으로 실증된 leakage 한계 $\\delta$가 추가 필요하며, 기존 조건 하에서는 $\\epsilon_\\mathrm{{code}}+4\\sqrt{{\\delta}}$ 상계가 사용된다. 상관된 고전 라벨 판독만으로는 완전 quantum instrument의 역작용을 인증할 수 없다.

## 2. 참고문헌 150편 확장 및 본문 분산

| 항목 | 확인 값 |
|---|---:|
| 기존 R53 참고문헌 보존 | {stat['R53_old_reference_count']}편 |
| R54 신규 문헌 | {stat['R54_new_reference_count']}편 |
| 전체 활성 문헌 | **{stat['R54_total_reference_count']}편** |
| 신규 문헌이 인용되는 본문 절·섹션 | **{stat['R54_references_spread_over_sections']}곳** |
| 미정의 인용 키 / 미인용 서지 | **0 / 0** |
| 신규 제목 정규화 중복 | **{stat['R54_title_normalization_duplicates']}건** |

문헌의 분야별 구성: 양자 불확정성·정보 {reference_groups['UNC']}편, Bell·얽힘 {reference_groups['BELL']}편, 오류정정·채널 {reference_groups['QEC']}편, 양자 측정기·instrument {reference_groups['INST']}편, 유한 전극·이온트랩·전자기 하드웨어 {reference_groups['HW']}편, 열커널·스펙트럼·위상 {reference_groups['HEAT']}편.

서지 수집 및 대조의 주된 근거는 Cambridge University Press의 양자정보 교재 참고문헌 목록, *Nature Reviews Materials*의 trapped-ion hardware 참고문헌, AMS/MathNet/저널 출판 목록 및 직접 확인한 몇몇 출판사 항목이다. 저자·제목의 정규화 중복은 배제했다. 다만 **신규 150편 전체의 DOI·권호·페이지를 각각 출판사 공식 원본과 일대일 대조한 단계까지는 완료되지 않았으므로**, 서지 메타데이터의 완전한 독립 검증으로 과장하지 않는다. 추적 가능한 `added_reference_catalog.json`과 `R54_REFERENCE_PROVENANCE.md`를 제공한다.

## 3. 제공된 이미지 삽입·해석

- 이미지: `R54_DEVICE_CONCEPT.jpeg`; 입력 JPEG과 SHA-256 일치.
- R42 유한 전극·RF 제어 대목 바로 앞에 **Figure 4**로 삽입하여 PDF **162쪽**에서 실제 표시를 확인함.
- 원본 이미지의 AC 위상 $0,\\pi/3,2\\pi/3$, 토로이드, proton ancilla 2개, Möbius boundary, readout electrode, ground plane을 유지.
- 이미지가 직접 표기한 `CONCEPTUAL DEVICE RENDER — NOT AN EXPERIMENTAL PHOTOGRAPH`를 논문 캡션에도 재차 명시.
- 이미지 내 $10\\,\\mu\\mathrm m$ 눈금은 **개념 표현**이며 계측된 공차나 제작 형상을 인증하지 않음. 이미지의 광선 오버레이도 계산된 3D Maxwell 메시 해로 취급하지 않음.

## 4. LaTeX·PDF 전체 형식검사

- 편집 PDF **{stat['R54_rendered_pages']}쪽**.
- LaTeX 라벨 **{stat['R54_source_labels']}개**, 중복 **{len(stat['R54_duplicate_labels'])}**, 미정의 참조 **{len(stat['R54_missing_ref_labels'])}**.
- 누락 그래픽 파일 **{len(stat['R54_missing_figures'])}**, 누락 분리 수학 소스 **{len(stat['R54_missing_tex_inputs'])}**.
- 빈 PDF 페이지 **{len(stat['R54_blank_pages'])}**, 페이지 영역 밖 텍스트 블록 **{len(stat['R54_text_overflow_pages'])}**.
- 과폭(overfull) 박스 **{stat['R54_overfull_box_messages']}**, 저충전(underfull) 박스 경고 **{stat['R54_underfull_box_messages']}**. 저충전 경고는 조판상의 비치명적 안내이며 완전 무경고 조판이라는 뜻은 아님.
- 미정의 인용·참조 컴파일 경고 없음. `pdflatex` 컴파일 정상 종료.
- R54 이미지 삽입 후 PDF 페이지 162를 렌더하여 캡션·눈금·원문 글자 표시 확인.

## 5. 숫자·코드 전수 회귀 재실행

기존 R53 기록의 검산 스크립트 **26/26건 PASS**, 신규 양자 instrument 증명 보조 스크립트 **1/1건 PASS**, 합계 **{len(reg)}/{len(reg)}건 PASS**. 각 로그는 `R54_LOGS/`에 있으며 실행 순서·반환코드·실행시간은 `regression_02.json`에 저장됨.

이들은 지정 방정식과 수치 인스턴스의 프로그램 회귀 검산 결과이다. 임의의 물성, 제작 오차, 측정 드리프트를 포괄한 보편 증명·실물 성능 시험과 동일하지 않다.

## 6. 내용 최종 판정

**검증된 범위 CLOSED:** 원본의 편집 보존, 본문 150건 서지 확장, 동일 논문으로 통합 컴파일, 제공된 이미지의 실제 삽입, 구조·참조·PDF 전체 감사, 기존 코드/신규 instrument 보조 코드 27개 재검산.

**R53의 기존 수학 정리는 원래 명시한 조건 하에서 유지:** 특히 rank-one 논리 instrument의 Stinespring 채널 상계 및 유한 통계 신뢰구간 등. 위 보존 감사가 모든 역사적 증명의 새롭고 독립적인 완전성 보증을 추가하는 것은 아님.

**NOT CLOSED:** 제작된 특정 장치 전체를 대상으로 한 3D Maxwell–전자–양성자–광자–재료 및 열/잡음/판독 결합의 **무조건적 99% 물리 측정 충실도 인증**. 그림·참고문헌 추가만으로 $\\|\\mathcal I_\\mathrm{{phys}}-\\mathcal I_0\\|_\\diamond\\le0.01$을 입증하지 않는다. 장치의 실제 경계조건/재료 물성, 실측 $q_s$, 모드 누설과 계측 독립성 확인이 별도로 필요하다.

## 7. 재현 및 무결성

`latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error -jobname=UNCERTAINTY_R54_CUMULATIVE UNCERTAINTY_R54_CUMULATIVE.tex` 명령으로 모든 동일 디렉터리 LaTeX 소스·그림에서 단일 논문을 재구축한다. `structure_validation_summary.json`, `regression_02.json`, `SHA256SUMS_R54.txt`, `zip_manifest.json`에 검산 및 무결성 자료를 포함한다.
'''
(root/'AUDIT_MASTER_KO_R54.md').write_text(report)

refprovenance=f'''# R54 Reference audit: 150 new references

Generated {now}. Ref keys R54New001--R54New150. New titles are individually distinct under normalized punctuation/case and distinct from the extracted titles of the 58 prior entries. All 150 are cited in 71 locations; all 208 bibitems have references in the combined source.

## Bibliographic provenance summary

The source tags indicate the bibliographic reference list or secondary index consulted during assembly, not independent publication-record confirmation for every specific item. Do not equate group membership with proof of a claimed physical device.

| Source-tag | New items |
|---|---:|
'''
for k,n in sorted(provenance.items(),key=lambda q:(-q[1],q[0])):refprovenance+=f'| {k} | {n} |\n'
refprovenance+='''
Principal cross-check starting points:
- Cambridge University Press, Mark M. Wilde, *Quantum Information Theory*, References: https://www.cambridge.org/core/books/abs/quantum-information-theory/references/D1BA7E245E773C65FBE8721492138035
- Brown et al., *Materials challenges for trapped-ion quantum computers*, *Nature Reviews Materials* (2021): https://www.nature.com/articles/s41578-021-00292-1
- NIST, *Surface science for improved ion traps*: https://www.nist.gov/publications/surface-science-improved-ion-traps
- Cambridge Core, *Non-Gaussian aspects of heat kernel behaviour* by E. B. Davies: https://www.cambridge.org/core/journals/journal-of-the-london-mathematical-society/article/abs/nongaussian-aspects-of-heat-kernel-behaviour/7B90885C30F1C8E6F7D4191893F59FC4
- APS, Wu–Yang 1975 gauge-field paper: https://journals.aps.org/prd/abstract/10.1103/PhysRevD.12.3845

**Verification status:** 150 works have unique titles in this corpus and are integrated with citation keys, but individual DOI, bibliographic formatting and article-to-claim concordance remain subject to article-by-article publisher check. Spot-checked publisher records are not extrapolated to all items.

Full bibliographic item data, author/title/journal/year and source category are in `added_reference_catalog.json`.
'''
(root/'R54_REFERENCE_PROVENANCE.md').write_text(refprovenance)

readme=f'''# UNCERTAINTY R54 — cumulative source package

- Completed: {now}
- Author: Mr.K
- Master output: `UNCERTAINTY_R54_CUMULATIVE.pdf` ({stat['R54_rendered_pages']} pages)
- Master LaTeX: `UNCERTAINTY_R54_CUMULATIVE.tex` (self-contained root; R38--R53 sections are separate input files but compile into **one article**)
- References: 58 original + 150 new = 208, all cited, distributed over 71 locations
- Image: `R54_DEVICE_CONCEPT.jpeg` (unchanged user-supplied *conceptual render*, not an experimental image); inserted as Figure 4 near R42.
- Structural audit and exact preservation checks: `structure_validation_summary.json` and `AUDIT_MASTER_KO_R54.md`
- Regression: 27 PASS; `regression_02.json` and `R54_LOGS/`
- Bibliographic records: `added_reference_catalog.json`, `R54_REFERENCE_PROVENANCE.md`
- Integrity: `SHA256SUMS_R54.txt` and `zip_manifest.json` (files listed inside archive)

## Build

Run inside archive root:

```shell
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error -jobname=UNCERTAINTY_R54_CUMULATIVE UNCERTAINTY_R54_CUMULATIVE.tex
```

Requires full TeX Live with `lmodern`, `amsmath`, `mathtools`, `mathrsfs`, `microtype`, `geometry`, `graphicx`, `hyperref`. To recheck the original-vs-updated byte-level invariant, `validation_summary_03.py` requires the original supplied R53 archive and JPEG under the paths identified in its source, or those paths must be changed to the original files' locations. Compilation itself does not require the R53 archive.

## Scientific limitation

R54 completes editorial integration, reference distribution and the listed structural/regression checks. It does **not** establish unconditional experimental 99% instrument fidelity or independent formal verification of each of the 284 proof environments. The R53 result is a mathematical sufficient condition on a 64-dimensional logical code; it requires measured instrument and leakage data to be transferred to a concrete device.
'''
(root/'README_KO_R54.md').write_text(readme)
print('reports generated',now)
