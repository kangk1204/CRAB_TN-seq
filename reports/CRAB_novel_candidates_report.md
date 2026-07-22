# CRAB Tn-seq 신규 내성 후보 유전자 발굴 리포트

## 1. 개요

*Acinetobacter baumannii* (CRAB) 다제내성 기전 중 기존 문헌에 보고되지 않은 신규 후보 유전자를
공개 Tn-seq 데이터 재분석으로 탐색했다. Geisinger et al. 2020 (Nat Commun, DOI
10.1038/s41467-020-18301-2)의 다중 항생제 매칭 패널(*A. baumannii* ATCC 17978, Himar1/Tn10
transposon insertion library)을 원 논문이 강조하지 않은 각도 — **여러 조건에 걸친 통합적 hit 패턴과
기존 27개 CRAB 내성유전자 세트 대비 신규성** — 으로 재분석했다.

## 2. 데이터 및 방법 요약

- **출처**: ENA/SRA 공개 데이터, BioProject PRJNA636211/637031/638316/638415/639060 (Geisinger lab, Tufts/Northeastern)
- **선정 조건**: 카바페넴(이미페넴 IMI, 설박탐 SUL) + 콜리스틴 계열(콜리스틴 COL, 폴리믹신B PB)을
  CRAB 우선조건으로, 플루오로퀴놀론/엽산대사억제제/리팜핀/아미노글리코사이드(LEV, TMPSMX, RIF, TOB)를
  특이성 대조군으로 사용 — 총 197개 run, 44GB
- **파이프라인**: cutadapt 품질 트리밍 → bowtie1(-v1 -m1 unique) ATCC17978 매핑(NZ_CP012004+pAB3) →
  pysam 5'말단 삽입위치 계수 → 유전자 좌표 매핑 → CPM 정규화 log2FC + Welch t-test + BH-FDR
- **필수유전자 판정**: 무처리 대조군 삽입밀도에 2-component GMM 적용, 539/3769 유전자 필수 판정
  (알려진 필수유전자로 검증: dnaA, gyrA/B, rpoB, ftsZ, rplA/B, rpsA/S 등)
- **방법론적 한계**: Tn-seq는 loss-of-function(기능 상실) 효과만 검출하므로, gyrA/parC(퀴놀론 표적
  point mutation), lpxA/C/D(필수 LPS 생합성) 등 point-mutation 기반 내성기전이나 초필수 유전자는
  데이터 부족(baseline reads 낮음)으로 통계 비교 불가(q=nan, 전체 행의 10.8%) — 이는 방법의 알려진
  한계이며 파이프라인 결함이 아니다.

## 3. 검증: 알려진 기전 재현

방법론 타당성 확인을 위해 알려진 CRAB 내성유전자를 조회한 결과, **adeJ/adeK**(adeIJK RND 유출펌프,
기존 27유전자 표에 이미 adeIJK로 등재)가 LEV·TMPSMX·RIF·SUL·TOB 5개 조건 모두에서 유의한 hit로 재현되었다
(log2FC -1.7~-6.3, 전 조건 q<0.05; adeJ는 LEV·TMPSMX에서 특히 강함 log2FC -3.2~-6.3, q<1e-7, adeK는 동일 조건에서 log2FC -3.0~-5.9, q<0.01) — 알려진 다제내성 기전이 정확히 검출됨을 확인했다.

## 4. 신규 후보 개요

CRAB 우선조건(IMI/SUL/COL/PB)에서 ≥1회 유의한 hit(q<0.05, log2FC<-1)를 보인 34개 유전자 중:
- **30개 = 완전 신규** (기존 27개 CRAB 내성유전자 어떤 가문과도 겹치지 않음)
- **2개 = 기존 가문의 신규 파라로그** (lpxL, lpxO — lpx LPS 변형 가문에 속하나 원 27유전자 표에는
  개별 명시되지 않음)
- **2개 = 기존 알려진 유전자** (adeJ, adeK — 원래 adeIJK로 이미 등재됨, 검증 목적으로 포함)

원 Geisinger 2020 논문의 headline hit(pbpG)는 후보 세트에 없음을 확인(재발견 우려 해소); lpsB는
현재 참조 유전체 주석에 해당 이름의 유전자가 없어 이 확인은 검증 불가.

## 5. 대표 신규 후보 (상위 10개, 콜리스틴/폴리믹신 특이 클러스터 포함)

가장 주목할 만한 발견은 염색체 상 **약 4.5kb 연속 구간(ACX60_RS02995 ~ RS03015)**에 위치한
당전이효소(glycosyltransferase) 유전자 클러스터로, 이 클러스터의 4개 유전자
(ACX60_RS02995, ACX60_RS03005, ACX60_RS03010, ghy)가 **콜리스틴·폴리믹신B 처리에서만 특이적으로**
강한 fitness 저하를 보였다(log2FC -3.1~-5.3, q<0.05; 대조 항생제에서는 대부분 영향 없음). 인접
유전자 wecB(장내세균 공통항원/표면다당류 생합성 관련)와의 유전체적 근접성으로 볼 때, 세포표면
다당류 구조 변형을 통한 폴리믹신 결합 회피 기전의 후보로 추정된다.

두 번째로 순위가 높은 ACX60_RS18565(AcrVA2 계열 anti-CRISPR 유사 단백질)는 6/8 조건에서 광범위하게
hit하여 특정 약물 기전보다는 일반적 스트레스 적응/피트니스 유전자일 가능성이 있어 해석에 주의가
필요하다.

기타 주목할 후보: BfmR(반응조절인자, 이미 알려진 global stress regulator이나 CRAB 맥락에서 콜리스틴
연관은 신규), Lon protease(AAA+ 프로테아제, 막 스트레스 단백질 항상성), PhoU(인산신호 복합체,
막스트레스와의 연관 보고 있음), ApbC(철-황 클러스터 운반).

## 6. 산출물

- `CRAB_novel_candidate_ranking.csv` — 34개 우선후보 전체 순위표 (조건별 log2FC/q값, 신규성 분류,
  단백질 주석 포함)
- `volcano_plots.png` — 8개 조건별 volcano plot (신규/기지 후보 색상 구분)
- `insertion_density_track.png` — 콜리스틴/폴리믹신 특이 유전자 클러스터의 삽입밀도 트랙
- `top_candidates_heatmap.png` — 상위 10개 신규 후보의 8조건 fitness heatmap
- `gene_essentiality_calls.csv`, `fitness_by_condition.csv`, `cross_condition_summary.csv` — 중간
  분석 테이블

## 7. 후속 검증 제안

이 결과는 전산 재분석에 의한 가설 생성 단계이다. 실제 CRAB 임상균주에서의 확증을 위해서는:
1. 클러스터 유전자(특히 RS02995/RS03005/RS03010/ghy) 단일 결손주 제작 후 콜리스틴 MIC 검증
2. LPS/지질A 구조 분석(질량분석)으로 표면다당류 변형 여부 직접 확인
3. 임상 CRAB 분리주 패널에서 해당 유전자좌의 자연 변이/발현 수준 조사
4. BfmR 조절 네트워크와 콜리스틴 내성의 연결고리 정밀 규명
