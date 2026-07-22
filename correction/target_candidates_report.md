# 항생제 개발 표적 후보 — 두 종류 (우리 Tn-seq 분석 기반)

우리 분석에서 도출 가능한 항생제 개발 표적을 두 종류로 나누어 정리한다. 두 표적군은
설계상 **완전히 분리**되어 있다(중복 0개): adjuvant 표적은 비필수 유전자의 hypersensitivity
신호에서, direct 표적은 필수유전자에서 나온다.

## 공통 전제 (모든 후보에 적용되는 한계)

- 분석 균주는 carbapenem-**감수성** ATCC 17978 → 여기서의 취약성은 intrinsic phenotype이며
  임상 CRAB 내성 극복 표적으로 직접 이전 불가.
- 따라서 아래 두 표는 **가설 수준 표적 후보**이며, 실제 개발 표적 격상에는 진짜 CRAB 균주
  (AB5075 등)에서의 isogenic KO + carbapenem MIC 검증이 선행되어야 한다.

## 표 A — Adjuvant(잠재화) 표적 후보

**논리**: 비필수 유전자를 파괴하면 특정 항생제 감수성이 증가(fitness<1) → 이 단백질을
억제하는 화합물은 그 자체로 항균제가 아니라 **기존 항생제의 보조제(adjuvant)**로 작동.

- 후보 수: 34개 (모두 비필수). 우선조건(IMI/SUL/COL/PB) hypersensitivity 신호 기준.
- 상위 후보: bfmR(2요소 조절), RS17735(phosphohexomutase), lpxO, galE, 콜리스틴/폴리믹신
  특이 당전이효소 클러스터(RS02995/03005/03010) 등.
- **중요 caveat**: 34개 중 34개가 operon 이웃을 가져 **polar-effect 위험**이 있다
  (Tn insertion 신호가 하류 유전자 침묵에서 왔을 수 있음). adjuvant 표적으로 확정하기 전
  STRING operon 맥락으로 반드시 검증 필요.
- novelty: 34/34가 이미 Geisinger 327 결정인자에 보고됨 → "재확인"이지 신규 발견 아님.

파일: `targets_adjuvant_potentiation.csv` (34행, 17열)

## 표 B — 직접 항균 표적 후보

**논리**: 필수유전자를 억제하면 균이 죽음 → inhibitor가 그 자체로 살균성 항생제 후보.

- 후보 수: 539개 (baseline 필수유전자, p_essential>0.9). 이 데이터로 새로 계산한 별도 트랙.
- 약물화 여부 분류:
  - **기존 약물표적 계열 84개** — 리보솜(rps/rpl), RNA 중합효소(rpo), gyrase, 세포벽 합성 등
    이미 항생제가 존재하는 검증된 표적. 새 화학종 개발엔 가치 있으나 표적 자체는 신규 아님.
  - **less-exploited 455개** — 기존 항생제가 직접 겨냥하지 않는 필수유전자로, **직접표적
    신규성 잠재력이 더 높음**. 특성화된 상위: erpA(Fe-S 조립), yihA(GTPase), ribA, trmD(tRNA
    메틸화), argS, atp 오페론(ATP synthase), secE(분비) 등.
- **중요**: 필수유전자 판정은 ATCC 17978 rich-medium Tn-seq에서 나온 것이므로, CRAB에서의
  필수성 재확인 + CRISPRi 취약성 데이터(mbio.02051-23, PMID 38126769) 및 AB5075 구조
  정보(structome, pro.3826, PMID 31930600) 교차확인이 필요.

파일: `targets_direct_antibacterial.csv` (539행, 16열)

## 두 접근의 비교

| | 표 A: Adjuvant | 표 B: Direct |
|---|---|---|
| 유전자 성격 | 비필수 (34개) | 필수 (539개) |
| 약물 작동방식 | 기존 항생제 보조제 | 단독 살균제 |
| Tn-seq 신호 | 약물 하 hypersensitivity | baseline 필수성 |
| 우리 데이터 강점 | 조건특이 신호 직접 측정 | 필수성 직접 측정 |
| 주요 한계 | polar-effect·재확인·감수성균주 | 다수 기존표적·감수성균주 |
| 신규성 | 낮음(327에 포함) | less-exploited 455개는 잠재적 |

## 권장

- **가장 방어 가능한 즉시 산출물**: 표 A를 저자 W(Supp Data 1)로 재판정 + operon polar-effect
  필터링한 "adjuvant 표적 가설" 목록. Tn-seq hypersensitivity screen이 실제로 잘하는 일이며,
  우리 데이터가 직접 측정한 신호다.
- **더 큰 신규성을 원한다면**: 표 B의 less-exploited 455개 → CRISPRi 취약성·구조 druggability로
  교차필터링. 단 이는 필수유전자 essentiality가 주 근거이고 항생제-조건 특이성은 아니다.
- 두 경우 모두 CRAB 균주 검증이 개발 표적 격상의 필수 관문이다.
