# CRAB Tn-seq: 신규 다제내성 후보 유전자 발굴

공개 Tn-seq 데이터를 재분석하여 카바페넴 내성 *Acinetobacter baumannii* (CRAB)의
신규 다제내성 관련 후보 유전자-단백질을 발굴한 재현 가능한 파이프라인과 결과.

## 개요

- **데이터 출처**: Geisinger et al. 2020, *Nat Commun* (DOI [10.1038/s41467-020-18301-2](https://doi.org/10.1038/s41467-020-18301-2))
- **균주**: *A. baumannii* ATCC 17978 (참조유전체 NZ_CP012004 + 플라스미드 pAB3 NZ_CP012005)
- **규모**: 197개 Tn10 계열 run · 총 1.78B reads · 8개 항생제 조건
- **최종 산출**: 34개 최우선 후보 유전자 (완전 신규 30 / 신규 파라로그 2 / 기지·양성대조 2)

## 핵심 발견

콜리스틴/폴리믹신 B 조건에서**만** 특이적으로 fitness 손실을 보이는 약 4.5kb 연속
당전이효소 유전자 클러스터(ACX60_RS02995–RS03015)를 최우선 후보로 도출.
알려진 AdeIJK 배출펌프 기전이 정확히 재현되어(플루오로퀴놀론 조건 log2FC −5.9~−6.5)
파이프라인의 타당성을 검증함.

## 저장소 구조

```
pipeline/
  crab_tnseq_pipeline.py          # 전체 파이프라인 개요 (10단계)
  crab_tnseq_pipeline_README.md   # 실행 가이드
  analysis/                       # 로컬 분석 코드 (필수유전자·fitness·novelty·순위)
  remote/                         # 원격 서버 job 스크립트 (다운로드·트리밍·매핑·집계)
results/                          # 분석 결과 테이블 (CSV)
reference/                        # 참조유전체 (FASTA + GFF3)
data/                             # 데이터셋 인벤토리, 기지 내성유전자 참조표
figures/                          # 시각화 (요약 슬라이드, 볼케이노, 히트맵 등)
reports/                          # 요약 리포트, 코드 검토 리포트, 설계 문서
```

## 주요 결과 파일

- `results/CRAB_novel_candidate_ranking.csv` — 34개 후보 최종 순위표
- `results/candidate_functional_annotation.csv` — 기능·도메인·operon 주석
- `reports/CRAB_novel_candidates_report.md` — 발견 요약 리포트
- `reports/code_review_report.md` — 파이프라인 코드 초정밀 검토 리포트
- `figures/slide1_methods_validation.png` — 방법·검증 슬라이드
- `figures/slide2_final_candidates.png` — 최종 후보·근거 슬라이드

## 방법 요약

품질관리(cutadapt) → Bowtie1 유일 매핑 → 5′말단 삽입위치 계수 → 유전자 집계 →
2성분 GMM 필수유전자 판정 → 조건별 fitness 비교(CPM → log2FC → Welch t-검정 → BH-FDR) →
우선조건(카바페넴·설박탐·콜리스틴·폴리믹신) ∩ 대조조건 교차분석 → 기존 CRAB 내성유전자
대비 신규성 판정 → UniProt/InterPro 기능 주석.

판정 기준: q<0.05 & log2FC<−1 (약물 처리 시 삽입 감소 = hypersensitivity 후보).

## 재현

`pipeline/crab_tnseq_pipeline.py`는 전체 절차를 함수 단위로 정리한 개요입니다.
실제 실행은 원격 컴퓨트(56-core 워크스테이션)에서 각 단계를 job으로 제출했으며,
원본 job 스크립트는 `pipeline/remote/`에 있습니다. 환경 요건은
`pipeline/crab_tnseq_pipeline_README.md` 참조.


---

## ⚠️ 중요 정정 (2026-07-22)

원 논문 원자료 대조 결과 **초기 "신규 34개 발견" 주장은 철회**되었습니다. 34개 후보 전부가 원 논문 Supplementary Data 2의 327개 감수성 결정인자에 이미 포함되어, 현재 결과는 신규 발견이 아니라 **기존 결정인자의 조건별 재랭킹**입니다. 저자 estimand(W) 교체 검증, polar-effect 검증, 진짜 CR 균주 AB5075 파이프라인 실증을 포함한 전체 정정 내용은 **[`correction/`](correction/) 디렉터리**를 참조하세요.
