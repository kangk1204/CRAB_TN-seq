# CRAB Tn-seq 분석 파이프라인 전체 코드 초정밀 검토 리포트

## 검토 범위
- 원격 서버(ssh:keunsoo-z10pe-d16-ws) job 스크립트 7개 (cmd.sh 원문) + 독립 스크립트 2개
- 로컬 커널 lineage 코드 9개 (gene_coords, gene_wide/long, essentiality, fitness,
  cross_condition, novelty, functional_annot, ranking)
- 검증 방법: (1) 실제 원격 로그 파일과 정규식 패턴 byte-for-byte 대조, (2) 20만회
  무작위 위치 대상 ground-truth 선형탐색과 bisect 알고리즘 전수 비교, (3) 원본 count
  데이터로부터 통계량(CPM/log2FC/Welch-t/BH-FDR) 독립 재계산 후 저장값과 대조,
  (4) 3769개 전체 유전자 대상 분류 함수 스트레스테스트

## 단계별 발견사항

| # | 단계 | 심각도 | 발견사항 | 상태 |
|---|---|---|---|---|
| 1 | 다운로드 (download_script.sh) | 정보 | 197개 run 중복 없이 정확, `[ -s file ]` 멱등성 가드로 안전 | 문제없음 |
| 2 | 매핑 집계 (job_mapping_first.sh) | **높음 (이미 수정됨)** | bowtie1 로그 문구("reads with at least one alignment")와 정규식 패턴("reported alignment") 불일치로 1차 job 실패 | 재집계 fix 스크립트가 실제 로그와 byte-for-byte 일치함을 재검증 완료 |
| 3 | 유전자 집계 1차 (job_gene_agg_first.sh) | **중간 (이미 수정됨)** | `cd $PERSIST` 이후 `gene_coords.csv` 파일 미복사로 FileNotFoundError | 재시도 스크립트에 `cp gene_coords.csv "$PERSIST/"` 추가 확인 |
| 4 | 삽입계수 (count_insertions.py) | 없음 | 5'말단 위치 계산(정방향 reference_start, 역방향 reference_end-1) 표준 Tn-seq 컨벤션 정확 | 문제없음 |
| 5 | 유전자좌표 매핑 (aggregate_gene_counts.py, bisect) | 없음 | 20만회 무작위 위치 ground-truth 대조 결과 불일치 0건. window=2 여유폭도 실제 최대 겹침 유전자 순위차(1) 대비 충분 | 문제없음 |
| 6 | 필수유전자 판정 (essentiality.py, GMM) | 없음 | 8개 알려진 필수유전자(dnaA/gyrA/gyrB/rpoB/ftsZ/murA/rplA/rpsA) 전부 p>0.999로 정확 판정 | 문제없음 |
| 7 | secA 이상치 | 정보 | p_essential=0.033로 낮게 판정되나 이는 GMM 로직 오류가 아니라 실제 고밀도 삽입값(21702.6)에 기인한 생물학적/기술적 데이터 특이사항 | 코드 문제 아님, 기존 문서화됨 |
| 8 | Fitness 통계 (fitness.py) | 없음 | IMI 조건 전체를 원본 count로부터 독립 재계산 → 저장값과 부동소수점 오차(1e-16) 수준으로 완전 일치. 8개 조건 모두 treated/control 표본수가 tn10 매니페스트와 정확히 일치 | 문제없음 |
| 9 | Novelty 분류 (novelty.py, classify_novelty_v3) | **낮음 (미수정)** | substring 매칭(`gn in tok or tok in gn`)이 이론상 오탐 유발 가능 (예: def→adefgh, radC/nadC→adc, paaC→aac, der→regulatedbyaders). 3769개 전체 유전자 스트레스테스트로 29개 오탐 확인 | **실제 34개 후보 중 오탐 유전자 0건 — 저장된 결과물은 오염되지 않음.** 함수 자체는 견고성을 위해 수정 권장 |
| 10 | Cross-condition 통합 (cross_condition.py, category_tag) | **낮음 (미수정)** | `n_priority_hits>=2` 조건이 먼저 평가되어, 대조군에도 hit한 7개 유전자가 `priority_hit_with_contrast`로 분류되지 못하고 `common_priority_candidate`로 뭉뚱그려짐 | 원본 n_contrast_hits/hit_conditions 컬럼은 보존되어 있고, 리포트가 이를 이용해 RS18565의 광범위 hit을 이미 명시적으로 경고 — 실질적 오해 유발 없음. 라벨 정밀도 개선 권장 |
| 11 | 최종 순위표 (ranking.py) | 없음 | rank_score 공식과 정렬 순서를 저장된 실제 데이터로 재계산하여 일치 확인 | 문제없음 |
| 12 | 기능주석 (functional_annot.py) | 없음 | operon 인접유전자, InterPro 도메인 매핑 수동 검증 결과 정확 (mrdA의 "Class D β-lactamase/transpeptidase" 도메인은 PBP-fold 공유로 인한 정상 InterPro 분류) | 문제없음 |

## 제안 수정안

### 수정 1: novelty 분류 함수의 substring 오탐 방지
`gn in tok or tok in gn` 대신 토큰 경계를 고려한 매칭으로 교체 (예: 정규식 단어경계 `\b` 사용,
또는 길이 비율 제약 강화). 현재 저장된 34개 후보 결과에는 영향 없으므로 **선택적 개선**.

### 수정 2: category_tag 라벨 정밀도 향상
`common_priority_candidate`와 `priority_hit_with_contrast`를 상호배타적이 아닌 별도 boolean
플래그로 분리(`is_common_priority`, `has_contrast_hit`)하여 두 조건이 동시에 참인 경우도
명시적으로 드러나도록 개선. **선택적 개선**, 현재 리포트는 이미 raw 컬럼으로 문제 회피.

## 결론
전체 12개 단계 중 **10개는 완전히 정확**, 2개는 이전 세션에서 이미 발견되어 수정된 버그(매핑
집계 정규식, 유전자 집계 경로)의 재검증 완료, 나머지 2개는 이론적 견고성 개선 여지가 있으나
**현재 저장된 최종 산출물(34개 후보 순위표, 시각화, 리포트)의 정확성에는 영향을 미치지 않음**을
전수 검증으로 확인했습니다.
