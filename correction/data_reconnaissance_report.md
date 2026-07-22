# 공개 데이터 재조사 리포트 — CRAB Tn-seq 분석 약점 보완

**작성 근거**: 외부 비평(검토 커밋 909f418) + 원자료 독립 검증. 이 리포트는 지적된 4대
약점을 보완할 공개 데이터가 존재하는지 총체적으로 조사한 결과다. 보고된 모든
accession/DOI/DB는 이번 조사에서 실제 조회·검증한 것만 포함한다.

## 조사 요약

| 약점 | 공개 데이터로 보완 가능? | 핵심 근거 |
|---|---|---|
| **W1 — 감수성 균주(ATCC 17978)** | **부분 가능** | AB5075/AB5075-UW(진짜 CR 균주) Tn-seq 4개 프로젝트 확인. 단 carbapenem+colistin 조건은 없음 |
| **W2 — novelty baseline 부실** | **가능** | 원 논문 327 결정인자 + 선행 Tn-seq/CRISPRi 15편 + 내성유전자 DB 4종 확보 |
| **W3 — insertion-level fitness 미재현** | **대체로 가능** | 원 논문 Supp Data 1에 20조건 per-gene W(저자 계산 estimator) 전부 공개 |
| **W4 — 임상·기능 검증 부재** | **자원은 확보, 실험은 wet-lab 필요** | AB5075 ordered Tn library + 검증된 mutant 세트 다수 + 기능주석 스택 가동 |

## W1 — 올바른 CRAB 균주 (부분 보완)

SRA/GEO/ArrayExpress 전수 조사로 A. baumannii 삽입서열분석 **18개 진짜 Tn-seq 프로젝트**를
식별(22개 BioProject 중 4개는 기존 mutant의 RNA-seq이라 제외). 핵심은 두 축이 **분리**돼 있다는 점:

- **올바른 균주, 조건 없음/부적합**: AB5075/AB5075-UW Tn-seq는 존재하나 —
  PRJNA397063(tobramycin), PRJEB72546(native ISAba13/H-NS 유전학), PRJNA308505(건조 스트레스),
  PRJNA243297(필수유전자 baseline) — **carbapenem/colistin 항생제 압력 하 데이터는 없음**.
- **올바른 조건, 부적합 균주**: carbapenem/colistin/다중항생제 + T1/T2 설계를 갖춘 데이터
  (PRJNA637031 imipenem+sulbactam, PRJNA488082 meropenem+fosfomycin,
  PRJNA486258 ceftazidime+colistin, PRJNA636211 colistin, PRJNA638415 polymyxin B,
  PRJNA638887 sulbactam, PRJNA639060 tobramycin+rifampicin)은 **전부 ATCC 17978(감수성)** —
  즉 우리가 이미 쓴 Geisinger 그룹 조건 패널이며 W1을 해결하지 못함.

**최상위 후보: PRJNA397063** (AB5075, tobramycin Tn-seq, Pre/TM timepoint 시리즈, 15 runs, raw FASTQ).
W1(올바른 CR 균주)을 실제 항생제-선택 설계와 input/output 구조로 해결하는 유일한 데이터셋.
다만 약물이 aminoglycoside라 다중항생제 매칭은 부분적(2/3점).

**정직한 공백**: (a) 진짜 CR 균주 + (b) carbapenem(±colistin) 선택 + T1/T2 를 **동시에** 갖춘
공개 Tn-seq는 존재하지 않는다. 이 실험은 아직 공개 예치되지 않았으며, 새 wet-lab Tn-seq가 필요(W4).

**결정적 선례**: ST2 임상 CRAB 균주에서 수행된 cefiderocol Tn-seq(DOI 10.1128/spectrum.03804-25, PMID 41660850, 2026) — 항생제 Tn-seq를 **진짜 CRAB 균주에서 직접** 수행할 수 있음을 입증. 재분석에 빠졌던 설계다.

## W2 — novelty baseline 강화 (보완 가능)

'진짜 신규성' 판정에 쓸 포괄적 prior 세트의 세 구성요소를 모두 확보:

1. **원 논문 정본** — Geisinger 2020 Supplementary Data 2 (327 결정인자 시트B, 245 시트C). 우리 34/34가 여기 포함(검증 완료).
2. **선행 기능유전체 연구 15편** — PubMed/PMC로 hit 목록 공개 확인. Tn-seq/INSeq/TraDIS
   (Gallagher 2015 필수유전자, aminoglycoside 10.1128/mBio.01655-17, ciprofloxacin 10.1128/mBio.01127-19,
   adjuvant 10.1128/mbio.03084-21, in-host 3편, hypermutator 10.1128/mbio.00966-25) +
   CRISPRi essentiality(JB.00565-20, mbio.02051-23, pgen.1011642).
3. **내성유전자 curated DB 4종** (다운로드·정량 완료):
   - NCBI AMRFinderPlus Reference Gene Catalog: 11,357행, blaOXA 1,409 alleles, carbapenem-subclass 1,874행
   - CARD: 6,052 homolog 모델, A. baumannii 헤더 753
   - ResFinder v2.6.0: 3,212 서열 (β-lactam 2,031 중 blaOXA 526, colistin 109)
   - BacMet2: 실험적 753종(AbeM efflux 포함) + 예측 A. baumannii 1,615

이 3층 prior에 대조하면 "27개 교과서 유전자에 없음"이 아니라 "실제로 선행 보고되지 않음"을 판정할 수 있다.

## W3 — insertion-level fitness (대체로 재현 가능)

**핵심 발견**: 원 논문 Supplementary Data 1(MOESM3)에 저자가 insertion-level W_i 방법으로 계산한
**per-gene fitness W(+s.d.+n)가 20개 항생제 조건 전부** 공개돼 있다(UNTX + IPM/MER/SLB/COL/PB 등,
Tn10 및 mariner, 3807행). 원 방법의 세부(population expansion 보정, gene 앞 90% insertion,
18 neutral gene 정규화, ≥3 insertion, ≥10% 차이, two-stage BKY FDR, TOB LOWESS 보정)도 확인.

따라서 우리의 단순 gene-level count log2FC를 **저자 계산 W로 대체**하면 estimand 불일치가 대부분 해소된다.
완전한 from-scratch insertion-level 재계산(개별 mutant t1→t2 frequency)은 원 raw sequencing 재처리가
필요하나, 방어 가능한 재분석에는 저자 W를 정본으로 쓰는 것으로 충분하다.

## W4 — 임상·기능 검증 자원 (자원 확보, 실험은 wet-lab)

- **AB5075 ordered transposon mutant library** (Manoil lab/U Washington, Gallagher 2015 PMC4438207) —
  각 후보 유전자의 isogenic knockout을 CR 균주에서 직접 확보 → carbapenem MIC/complementation 검증 경로.
- **기존 검증 mutant 세트 다수** — aminoglycoside 594 validated mutants(mBio.01655-17), adjuvant-blind
  mutants, CRISPRi arrayed knockdowns 등. 후보 신규성 주장 전 반드시 대조.
- **기능주석 스택 가동 확인** — UniProt, InterPro(도메인), STRING v12(taxid 470, operon/polar-effect 평가).
  공백: MyGene은 AB5075 ABUW_ locus tag 미색인(서열로 매핑 필요), QuickGO는 unreviewed A. baumannii
  GO 커버리지 거의 0(InterPro/STRING로 대체).

**한계**: in vitro 검증 자체는 데이터 재조사로 보완 불가 — 자원 목록화까지가 in silico 범위이며,
실제 MIC/knockout은 wet-lab 단계다.

## 종합 결론

- 이번 재조사로 **W2·W3는 공개 데이터로 확실히 보완 가능**, **W1은 부분 보완(올바른 균주는 있으나
  이상적 조건 매칭 불가)**, **W4는 자원은 갖췄으나 실험이 필요**함이 확인됐다.
- 가장 방어 가능한 즉시 개선 경로: (1) 원 논문 W(Supp Data 1)로 estimand 교체, (2) 327+DB baseline으로
  novelty 재판정, (3) 결과를 "감수성 ATCC 17978에서의 조건특이적 재랭킹"으로 정직하게 프레이밍.
- CRAB 기전 주장으로 격상하려면 AB5075 계열에서의 carbapenem+colistin Tn-seq(신규 wet-lab) 또는
  최소한 후보 유전자의 AB5075 isogenic KO MIC 검증이 필요하다.

*상세 데이터셋 목록: weakness_remediation_ranking.csv (32행). 근거 파일: crab_strain_tnseq_candidates.csv,
novelty_baseline_sources.csv, validation_functional_resources.md, source_method_and_data.json.*
