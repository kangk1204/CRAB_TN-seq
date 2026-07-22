# 정정 및 재분석 (2026-07-22)

원 논문(Geisinger et al. 2020, Nat Commun) 원자료와의 직접 대조로 **초기 "신규 34개 발견" 주장을
철회**하고, 이를 정직하게 정정·보강한 결과를 모은 디렉터리입니다.

## 핵심 정정 사항

1. **원 결론 철회 — 재랭킹이 맞다**
   - 우리 34개 후보 **전부(34/34)가 원 논문 Supplementary Data 2의 327개 감수성 결정인자에 이미 포함**.
   - 33/34는 우리 선택 조건에서도 원 논문이 이미 hit로 판정. → 신규 발견이 아니라 **기존 결정인자의 조건별 재랭킹**.
   - 검증표: `novelty_reality_check.csv`, 메모: `novelty_correction_memo.md`

2. **4대 약점 정식화 및 공개 데이터 재조사**
   - W1(균주), W2(novelty baseline), W3(estimand), W4(검증부재)를 정식화.
   - 공개 데이터 총조사: `data_reconnaissance_report.md`, `weakness_remediation_ranking.csv`, `crab_public_data_survey.csv`, `ab5075_tnseq_breakdown.csv`
   - 정정 설계·실행계획: `corrected_reanalysis_design.md`, `next_steps_execution_plan.md`

3. **W3 해소 — 저자 W로 estimand 교체** (`figures/estimand_correction_authorW.png`)
   - 원 논문 Supplementary Data 1의 저자 계산 insertion-level fitness W(20조건)로 교체.
   - 우리 log2FC ↔ 저자 W: **Spearman ρ=0.67 (p<2e-5)** — 유의하게 일치.
   - 평가 가능한 **33/34가 저자 W로도 fitness 감소 재확인**(ftsW 1개는 mutant 없어 판정불가).
   - 통합 재랭킹: `corrected_target_ranking_authorW.csv`

4. **polar-effect 검증** (`figures/polar_effect_verdict.png`)
   - adjuvant 후보 34개 중 **23개가 operon polar-effect 필터 통과**(진짜 高위험은 RS03410 1개).
   - 판정 근거: 유전체 operon 구조 단독(하류 same-strand 필수유전자 인접). STRING은 보조자료(10/34 커버, 미사용).
   - 표: `polar_effect_verdict.csv`

5. **두 종류 표적 후보** (`figures/target_candidate_comparison.png`, `target_candidates_report.md`)
   - Adjuvant(잠재화) 표적 34개(비필수, hypersensitivity): `targets_adjuvant_potentiation.csv`
   - 직접 항균 표적 539개(필수유전자; 84 기존표적계열 / 455 less-exploited): `targets_direct_antibacterial.csv`

6. **W1 부분 실증 — 진짜 CR 균주 AB5075** (`figures/ab5075_pipeline_validation.png`)
   - AB5075 tobramycin Tn-seq(PRJNA397063, 14 runs)를 우리 파이프라인으로 완주(참조 GCF_000963815.1).
   - 매핑률 49–93%(평균 81%, 6/14가 78% 미만 — 균일하지 않음).
   - **파이프라인 검증**: 아미노글리코사이드 변형효소 AAC(6')-Ib3·ANT(2'')-Ia(aadB)가 tobramycin hit으로 정확히 검출 — 생물학적으로 옳은 방향.
   - 교차균주 겹침: adeK(배출펌프) 1개.
   - 결과: `ab5075_tobramycin_fitness.csv`, `gene_counts_ab5075_wide.csv`, `mapping_summary_ab5075.csv`

## 정정된 결론 (한 문장)

이 프로젝트는 **carbapenem-감수성 ATCC 17978에서 이미 보고된 감수성 결정인자를 조건별로 재랭킹한
탐색적 재분석**이다. estimand를 저자 W로 교체해 통계 정합성을 확인했고, 진짜 CR 균주 AB5075에서
파이프라인이 알려진 내성 결정인자를 정확히 검출함을 실증했다. 신규 기전·검증 약물표적을 제시하지는
못하지만, **방법론적으로 타당하고 estimand가 정합적인 재분석 + 진짜 CR 균주 파이프라인 검증**이라는
방어 가능한 위치에 있다. 모든 표적 후보는 가설 수준이며, 개발 표적 격상엔 CRAB isogenic KO+MIC 검증이 필수.
