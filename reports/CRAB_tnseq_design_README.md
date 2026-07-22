# CRAB Tn-seq re-analysis — dataset & design provenance

## Source dataset
**Geisinger E, et al. Nat Commun 2020;11:4522. DOI 10.1038/s41467-020-18301-2 (PMC7481262); Author Correction DOI 10.1038/s41467-020-20098-z (PMC7686321, volume/page not verified in this session).**

All public Tn-seq reads deposited under NCBI SRA (Geisinger lab, Tufts/Northeastern).
Single matched strain, single method → directly supports the multi-antibiotic comparison goal.

- **Strain:** A. baumannii ATCC 17978
- **Reference genome:** chromosome `NZ_CP012004` + plasmid pAB3 `NZ_CP012005`
- **Transposons:** Tn10 (>60,000 mutants, 10 pools); Himar1 mariner (>85,000 mutants, 10 pools; TA-site)

## Experimental design (competitive fitness Tn-seq)
Competitive fitness: 10 pools grown ±antibiotic from A600 0.003 to 0.5-1 (~8 doublings); DNA at t1(start) and t2(end); insertion sites PCR-amplified + sequenced.

- **Drug dose:** sub-MIC, 20-30% growth-rate reduction (sulbactam also a lower 10-15% dose); doses in Suppl Table 1.
- **Fitness metric:** Per-mutant Wi from frequency change t1->t2 normalized to population expansion d (van Opijnen eq.); aggregated to gene-level fitness. Fitness<1 under drug = increased susceptibility (candidate intrinsic-resistance/tolerance determinant).
- **Mapping:** reads processed (BBDuk, FASTX-toolkit); Bowtie 1.1.2 to NZ_CP012004 + NZ_CP012005.
- **Position-bias handling:** TOB: LOWESS-normalized (origin-terminus bias); LEV: prophage-region artifact.

## Novelty definition for THIS re-analysis
Geisinger already reported per-antibiotic determinants (Suppl Data 2). NOVELTY for our re-analysis = candidates NOT in the canonical CRAB resistance-gene set (our CRAB_resistance_genes.csv) AND ideally cross-condition patterns they did not emphasize. We must not re-claim their headline hits (e.g. pbpG/lpsB) as our discovery.

## Antibiotic conditions available (matched ATCC 17978)
| Class | Drug | BioProject |
|---|---|---|
| Carbapenem | imipenem | PRJNA637031 |
| Carbapenem | meropenem | PRJNA488082 |
| Carbapenem+inhibitor | imipenem+sulbactam / sulbactam | PRJNA637031 / PRJNA638887 |
| Colistin class | polymyxin B | PRJNA638415 |
| Colistin class | colistin | PRJNA636211, PRJNA486258 |
| Cephalosporin | ceftazidime | PRJNA486258 |
| Fluoroquinolone | levofloxacin | PRJNA638316 |
| Aminoglycoside | tobramycin | PRJNA639060 |
| Others | rifampicin, chloramphenicol, tigecycline, aztreonam, mecillinam, azithromycin, A22, fosfomycin, SXT | (as listed) |
| Reference | LB growth pools | PRJNA668602 |

**CRAB-priority core:** carbapenem (imipenem, meropenem) + colistin-class (polymyxin B, colistin).
Other antibiotics serve as the specificity contrast (common vs drug-specific determinants).
