# 다음 단계 실행 계획 · 우선순위 · 리스크

정정 설계(corrected_reanalysis_design.md)를 실행에 옮기기 위한 우선순위·컴퓨트·리스크 정리.

## 우선순위 (P1 = 즉시, 데이터로 가능)

### P1-A. Estimand 교체 — 저자 W로 재판정 (D1)
- **작업**: Geisinger Supp Data 1의 per-gene W(20조건)를 로드 → 우리 8조건에 매핑 →
  W(treated) vs W(untreated) 재비교, n<3 제외. 우리 count-log2FC와 상관 확인.
- **컴퓨트**: 로컬(수 분). 원 raw 재처리 불필요.
- **산출**: 저자-W 기반 재순위표 + count-log2FC 대비 비교 플롯.

### P1-B. Novelty 재정의 — 327+15편+DB4종 baseline (D3)
- **작업**: 3층 prior 세트를 통합 인덱스로 구축 → 34개(및 확장 후보) 대조 → novel/re-identified 재라벨.
- **컴퓨트**: 로컬. DB 파싱(이미 sub-agent가 다운로드·정량).
- **산출**: 정정된 novelty 판정표 + "re-identified가 대부분"이라는 정직한 결과.

### P1-C. 산출물 재프레이밍 (D2 프레이밍)
- **작업**: GitHub 저장소의 순위표·리포트·슬라이드·README에서 "신규/CRAB 핵심기전/polymyxin-specific
  novel cluster/재현 가능한 전체 파이프라인" 표현 철회 → "감수성 ATCC 17978 조건특이적 재랭킹"으로 수정 후 재푸시.
- **컴퓨트**: 로컬.
- **의존**: P1-A, P1-B 결과 반영 후 진행.

## 우선순위 (P2 = 중기, 추가 데이터 처리)

### P2-A. AB5075 균주 교차대조 (D2)
- **작업**: PRJNA397063(AB5075 tobramycin Tn-seq) FASTQ 다운로드 → AB5075-UW 참조유전체로 매핑 →
  fitness 계산 → ATCC 17978 tobramycin 결과와 ortholog 수준 교차대조.
- **컴퓨트**: 원격(ssh:keunsoo-z10pe-d16-ws). 15 runs, 기존 파이프라인 재사용. 다운로드 수 GB + 매핑 수십 분.
- **리스크**: locus-tag 체계 상이(ABUW_ vs ACX60_) → 서열 기반 ortholog 매핑 필요. Tn-seq Circle 방법이
  기존 mariner/Tn10과 라이브러리 구조 달라 파이프라인 조정 필요.

### P2-B. Polar-effect 평가 (D5 일부)
- **작업**: STRING v12(taxid 470)로 상위 후보의 operon 이웃 확인 → 하류 필수유전자 침묵 위양성 배제.
- **컴퓨트**: 로컬 + MCP 조회.

## 우선순위 (P3 = wet-lab, 데이터로 불가)

### P3. AB5075 isogenic KO 검증 (D5)
- **작업**: 상위 후보의 AB5075 ortholog mutant를 Manoil lab library에서 주문 → carbapenem MIC +
  complementation. 이상적으로 AB5075에서 carbapenem+colistin Tn-seq 신규 수행.
- **컴퓨트**: 해당 없음(실험실 작업).
- **리스크**: 시간·비용·기관 협력 필요. in silico 재분석 범위 밖 — 별도 프로젝트.

## 리스크 총괄

| 리스크 | 영향 | 완화 |
|---|---|---|
| 저자 W가 우리 조건 조합과 정확히 매핑 안 될 수 있음 | P1-A 부분 제약 | 조건명 대조표 먼저 작성, 매핑 실패 시 명시 |
| Novelty 재정의 후 "신규 0건"일 가능성 | 결론 약화 | 정직하게 보고; 가치는 조건특이성 재랭킹으로 재정의 |
| AB5075 데이터 균주/방법 이질성 | P2-A 재현 난이도 | Tn-seq Circle 방법 문서 확인 후 파이프라인 조정 |
| 재프레이밍이 기존 발표/문서와 충돌 | 대외 커뮤니케이션 | 정정 메모(novelty_correction_memo.md)를 근거로 명시적 정정 |
| CRAB 기전 주장의 근본 한계 | 프로젝트 범위 | P3(wet-lab) 없이는 "탐색적 재분석"으로 한정 |

## 권장 실행 순서

1. **P1-A → P1-B**(로컬, 즉시) → 결과 확인
2. **P1-C**(재프레이밍·재푸시) — 사용자 승인 후
3. **P2-A**(AB5075 교차대조) — 균주-불변 후보를 찾으면 W1을 실질 보강
4. **P2-B**(polar-effect) — 최종 후보 정제
5. **P3**(wet-lab) — 별도 제안서로 분리

가장 큰 즉시 가치는 P1(estimand 교체 + novelty 재정의 + 정직한 재프레이밍)이며,
이것만으로도 분석이 "방어 가능한 탐색적 재분석"으로 격상된다. CRAB 기전 주장으로의
격상은 P2-A(부분) + P3(wet-lab)에 달려 있다.
