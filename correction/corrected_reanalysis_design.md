# 정정된 재분석 설계 문서

지적된 4대 약점을 반영하여 재분석을 재설계한다. 각 설계 결정은 공개 데이터 재조사
(data_reconnaissance_report.md)에서 확인된 자원에 근거한다.

## 설계 원칙

기존 분석은 "감수성 ATCC 17978에서 기존 보고된 감수성 결정인자를 단순화된 gene-level
count로 재순위화한 탐색적 분석"이었다. 정정 설계의 목표는 **방어 가능한 재분석**으로
격상하는 것이며, 데이터로 해결 가능한 것과 wet-lab이 필요한 것을 명확히 구분한다.

## D1 — Estimand 교체: 저자 계산 W 사용 (W3 해결)

- **변경 전**: gene-level read count 합산 → CPM → log2(CPM+1) → T2 treated vs T2 control Welch t-test → BH.
- **변경 후**: 원 논문 **Supplementary Data 1의 per-gene fitness W**(insertion-level W_i estimator,
  population expansion 보정·90% rule·18 neutral gene 정규화 반영, 20조건 전부)를 정본 fitness로 사용.
  - 조건별 W(treated) vs W(untreated)를 비교하되, s.d.와 n이 제공되므로 n<3 유전자는 제외(원 논문 기준).
  - 우리의 count-기반 log2FC는 **보조 지표**로만 병기하고, 주 판정은 저자 W로 한다.
- **완전 재계산이 필요한 경우**(개별 mutant t1→t2 frequency로 W를 처음부터 재계산)에는 원 raw
  sequencing 재처리 + TRANSIT 등 insertion-level 도구가 필요 — 이는 선택적 확장(D5 참조).

## D2 — 올바른 균주 (W1: 부분 해결)

- ATCC 17978은 carbapenem-**감수성**이므로 CRAB 기전 주장 불가. 대응:
  1. **즉시(공개 데이터)**: AB5075 tobramycin Tn-seq(PRJNA397063)로 CR-균주 배경에서의 fitness 패턴을
     확보하고, ATCC 17978 결과와 **교차 대조**하여 균주-불변 후보와 균주-특이 후보를 구분.
  2. **CR-균주 + carbapenem/colistin 조건**은 공개 데이터에 없음 → D5(신규 wet-lab)로 이관.
- **프레이밍 정정**: 모든 산출물에서 "CRAB 다제내성 핵심기전"·"신규 발견" 표현을 철회하고,
  "carbapenem-감수성 ATCC 17978에서 기존 보고 감수성 결정인자의 조건특이적 재랭킹"으로 재기술.

## D3 — 327 baseline 기반 novelty 재정의 (W2 해결)

- **변경 전**: 27개 교과서 유전자표에만 대조 → 34/34가 실제로는 기존 보고.
- **변경 후**: 3층 prior 세트에 대조:
  1. Geisinger 2020 Supp Data 2 (327 결정인자 + 245 fitness-decrease + 125 fitness-increase)
  2. 선행 A. baumannii Tn-seq/CRISPRi hit 목록 15편(novelty_baseline_sources.csv)
  3. 내성유전자 DB 4종(AMRFinderPlus/CARD/ResFinder/BacMet2)
- novelty 라벨은 "이 3층 어디에도 없음"일 때만 부여. 그렇지 않으면 "재확인(re-identified)"으로 분류.
- 우리 34개 후보는 D3 적용 시 대부분 "re-identified"가 될 것으로 예상 — 이는 정직한 결과이며,
  재랭킹의 가치는 조건특이성 관점(예: 우선조건 특이 vs 대조조건 중복 구분)에서 찾는다.

## D4 — MDR 재정의 (W1/W2 관련)

- **변경 전**: 우선 4조건(IMI/SUL/COL/PB) 중 ≥2 hit = "다제내성 핵심". 그러나 이는 감수성 균주의
  intrinsic 취약성이며 임상 MDR과 무관.
- **변경 후**: MDR 관련성은 (a) 서로 다른 **약물 계열**(β-lactam vs polymyxin vs aminoglycoside 등)에
  걸친 fitness 손실 + (b) 대조조건 비특이성 배제 + (c) 내성유전자 DB에서의 기지 여부를 함께 고려.
  - 계열 교차성(class-spanning)을 명시적 지표로 계산하고, 단일 계열 내 다조건 hit과 구분.
  - "hypersensitivity determinant"(파괴 시 감수성 증가)와 "resistance determinant"(파괴 시 내성 감소)를
    fitness 방향으로 명확히 구분 — 현재는 fitness<1(감소)만 봤으나 방향 해석을 정확히 기술.

## D5 — 선택적 확장 (wet-lab, W4)

- **후보 검증**: AB5075 ordered Tn library(Gallagher 2015)에서 상위 후보의 isogenic KO를 주문 →
  carbapenem MIC + complementation. ATCC 17978 locus(ACX60_/A1S_)를 AB5075 ABUW_ ortholog로 서열 매핑 필요.
- **polar-effect 평가**: STRING v12(taxid 470)로 각 후보의 operon 이웃 확인 — Tn insertion 신호가
  하류 필수유전자 침묵에서 온 위양성인지 배제.
- **이상적 실험**: AB5075 계열에서 carbapenem+colistin Tn-seq 신규 수행(공개 데이터 공백을 메움).

## 데이터로 해결 가능 vs 불가 요약

| 설계 | 공개 데이터로 가능? | 필요 자원 |
|---|---|---|
| D1 estimand 교체 | 예 | Supp Data 1 (확보) |
| D2 균주 교차대조 | 부분 | PRJNA397063 FASTQ 재처리 |
| D3 novelty 재정의 | 예 | 327+15편+DB4종 (확보) |
| D4 MDR 재정의 | 예 | 기존 결과 + DB |
| D5 wet-lab 검증 | 아니오 | AB5075 library + 실험 |
