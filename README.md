# scRNA-seq Cancer Immunology Analysis

Single-cell RNA sequencing pipeline for reproducible macrophage-associated immune state characterization in lung cancer tumor microenvironment

---

## KEY Findings
- **Canonical TAM state 독립성**: C1QC/SPP1/ISG15-associated TAM이 vs-rest·pairwise 직접비교 모두에서 각자의 signature를 유지 (transcriptional 분리 이중검증)
- **Pan-cancer 재현성**: 8개 암종에서 subtype 구조 재현 — C1QC는 보편적, SPP1·ISG15는 암종 특이적 분포
- **ISG15+ IFN-TAM의 면역 생태계 특이성**: sample-level에서 ISG15+ TAM만 lymphoid/NK niche와 유의하게 연관 (T cell r=0.84, FDR<0.05); C1QC·SPP1은 FDR 보정 후 비유의 -> 특정 immune niche와의 선택적 결합 시사
- **(진행중) Spatial 검증**: 위 연관을 spatial transcriptomics niche 분석으로 확인 중

---

## Research Question
> **Phase 1**  
> GEO 공개 데이터(GSE127465)를 직접 전처리해서 폐암 tumor-infiltrating immune cell을 UMAP으로 시각화하고 세포 타입을 annotation할 수 있는가?

> **Phase 2**  
> "폐암 TME에서 macrophage-associated immune state(C1QC / SPP1 / ISG15 program)는 단일 데이터셋 내에서 통계적으로 구별 가능하며, pan-cancer 코호트에서도 재현 가능한 패턴으로 관찰되는가? 또한 annotation의 불확실성이 있는 population은 transcriptional evidence로 어떻게 해소되는가? 나아가 sample 간 TAM subtype 차이는 전체 TME immune ecosystem의 차이와 연결되는가?"
> 

> **Phase 3**  
> “scRNA-seq에서 정의한 C1QC-associated 및 SPP1-associated TAM program은 종양 조직 내에서 서로 다른 spatial niche 및 local cellular context와 연관되는가?”
> 

---

## Background
- Single-cell RNA sequencing(scRNA-seq)은 개별 세포 수준에서 유전자 발현을 측정한다.  
- Tumor Microenvironment(TME)는 암세포와 면역세포, 기질세포가 공존하는 복잡한 생태계로, 면역치료 반응의 핵심 결정 인자로 주목받고 있다.  
- 본 프로젝트는 TAM-associated transcriptional state를 세포 단위에서 탐색한 뒤 sample-level immune ecosystem 및 spatial niche와의 연결을 단계적으로 분석하는 것을 목표로 한다.

---

# Phase 1: 전처리 및 Macrophage Input 구축

GSE127465 (Zilionis 2019, NSCLC, inDrop; 26 samples, tumor + blood)를 QC 후 44,860 cells로 정리하고,
표준 파이프라인(normalization → HVG → PCA → Harmony → Leiden)으로 broad cell type을 annotation하였다.

이후 Neutrophil-like를 포함한 myeloid 계열 cluster 4개(16,728 cells)를 후보로 넓게 추출해 재클러스터링하고,
원 논문 Figure 5B의 reference state(hMono / hMac / hMonoDC) score로 `Mono_like` / `Mac_like` / `MonoDC_like`를 구분하였다.
이때 Phase 2와 순환이 생기지 않도록 TAM subtype 핵심 유전자(C1QC, SPP1, ISG15 등)는 reference signature에서 제외하였다.
최종 `Mac_like` 4,965 cells를 Phase 2 TAM subtype 분석의 input으로 사용하였다.

![Phase1 Broad Cell-Type Annotation](docs/figures/phase1_broad_celltype_annotation.png)

상세 (파라미터, 세포 분포, QC 임계값 검증): [phase1_scrna/README.md](phase1_scrna/README.md)

---

# Phase 2: Macrophage-Associated Immune State Analysis

앵커 논문(Nguyen et al., *Cancer Immunol Res* 2026)의 pan-cancer macrophage lineage 분류를 참조하여,
GSE127465 폐암 데이터에서 C1QC-, SPP1-, ISG15-associated TAM program의 전사적 특징을 탐색하고
별도 pan-cancer 데이터에서 관련 macrophage state 분포를 비교하였다.

> 데이터 원논문: Zilionis et al., *Immunity* 2019 (GSE127465) / 앵커 논문: Nguyen TDT et al., *Cancer Immunol Res* 2026;14:350–66

---

## Phase 2a-1. 초기 TAM subtype calling

Phase 1에서 정제된 `Mac_like` 세포(4,965 cells)만 대상으로 HVG(2,000, batch_key=sample) / PCA(n_pcs=10) / Harmony(sample) / Leiden을 다시 수행하였다. 전체 데이터 임베딩에서는 TAM subtype 신호가 major lineage 분산에 묻히기 때문이다.
Leiden resolution은 0.1~0.7에서 silhouette score로 비교하였고(0.1이 가장 높지만 2개 cluster로 과도하게 coarse), fragmentation과의 균형을 고려해 **0.4(8개 cluster)** 를 선택하였다.

앵커 논문 Table S3에서 avg_log2FC와 특이성(pct.1 − pct.2)을 기준으로 marker를 골라 gene-set score를 계산하고, 점수 절대값이 아닌 **cluster 간 순위**로 subtype을 매핑하였다(세트 크기가 4~8개로 달라 점수 스케일 차이를 피하기 위함).

![Initial TAM Subtype Dotplot](docs/figures/phase2_tam_subtype_dotplot.png)

---

## Phase 2a-2. DEG 기반 검증 및 최종 annotation

### DEG-A: 각 subtype vs 나머지 macrophage

각 cluster의 DEG 상위 50개(Wilcoxon, upregulated)와 앵커 논문 Table S3 signature(각 상위 25개)의 overlap을 hypergeometric test로 평가하였다.

| Subtype | Best-matched signature | Overlap | p | 초기 calling marker 제외 후 | p |
|---|---|---:|---:|---:|---:|
| C1QC-associated TAM | Activated C1QC+ | 14 / 25 | 7.1e-36 | 7 / 17 | 4.3e-17 |
| SPP1-associated TAM | SPP1+ | 8 / 25 | 2.4e-18 | 6 / 20 | 8.2e-14 |
| ISG15-associated TAM | ISG15+ | 15 / 25 | 4.5e-39 | 11 / 20 | 3.6e-28 |
| FCN1+ monocyte-like | — | 0 / 25 | — | — | — |

(universe = 41,861 genes, 우연 기대 overlap ≈ 0.02–0.03개. universe를 macrophage 발현 유전자 27,761개로 바꿔도 결론 동일)

**순환 검증:** 초기 calling에 사용한 marker 21개는 이름을 붙일 때 쓴 유전자라 DEG에서 다시 나오는 것이 당연하다. 이를 DEG 리스트·signature·universe에서 모두 제외해도 overlap은 기대값을 크게 상회하여, 선택한 marker 밖에서도 앵커 논문과 같은 program이 관찰됨을 확인하였다.

**재해석된 population**
- **FCN1+ monocyte-like / inflammatory myeloid** (초기 `Unresolved TAM-like`): 4개 TAM signature 어느 것과도 overlap이 없었고, 상위 DEG(FCN1, S100A12, S100A8, CX3CR1, SELL)가 monocyte-like program을 보여 canonical TAM 비교에서 제외하였다.
- **FABP4⁺ tMac7-like macrophage** (초기 `C1QC/SPP1 mixed-program TAM candidate`): 상위 DEG가 C1QC/SPP1 program이 아니라 FABP4, GPD1, MME, PCOLCE2, RBP4, MARCO 등 폐포 대식세포 계열 marker였다. 데이터 원논문 저자 라벨과 대조한 결과 이 집단의 75%가 tMac7이었고, 저자 tMac7의 74%가 이 집단으로 분류되었다. C1QC/SPP1의 중간 상태가 아닌 별개 집단으로 재해석하였다.
- **ISG15-associated TAM** (초기 candidate): ISG15+ signature와 15/25 overlap으로 candidate 표기를 제거하였다. 저자 tMac9의 73%가 이 집단으로 분류되었으며, 나머지 세포는 주로 저자 tMac3·tMac8 유래였다.

### DEG-B: canonical TAM 간 직접 비교

C1QC, SPP1, ISG15-associated TAM 3개만 pairwise로 직접 비교(Wilcoxon)하여, DEG-A에서 본 차이가 다른 TAM과의 직접 비교에서도 유지되는지 확인하였다.

| Comparison | Best-matched signature | Overlap |
|---|---|---:|
| C1QC > SPP1 | Resting C1QC+ | 12 / 25 |
| SPP1 > C1QC | SPP1+ | 8 / 25 |
| C1QC > ISG15 | Activated C1QC+ | 9 / 25 |
| ISG15 > C1QC | ISG15+ | 15 / 25 |
| SPP1 > ISG15 | SPP1+ | 11 / 25 |
| ISG15 > SPP1 | ISG15+ | 10 / 25 |

모든 비교에서 각 subtype은 자기 signature와 가장 많이 겹쳤다. C1QC는 비교 상대에 따라 best-match가 Activated ↔ Resting으로 바뀌어, 이 데이터에서는 두 program이 분리되지 않는다고 보고 C1QC-associated TAM으로 통합하였다.

![DEG-B Direct Comparison Heatmap](docs/figures/phase2_02_Canonical_TAM_state_direct_comparison_heatmap.png)

---

### Final annotation summary

| 최종 라벨 (`tam_subtype_revised`) | 세포 수 | 비율 |
|---|---:|---:|
| C1QC-associated TAM | 2,012 | 40.5% |
| SPP1-associated TAM | 1,358 | 27.4% |
| FCN1+ monocyte-like / inflammatory myeloid | 1,061 | 21.4% |
| FABP4⁺ tMac7-like macrophage | 273 | 5.5% |
| ISG15-associated TAM | 261 | 5.3% |

(총 4,965 cells. 재명명 라벨은 `GSE127465_mac_phase2a_deg_revised.h5ad`에 별도 컬럼으로 저장. Phase 2c·3은 기존 `tam_subtype_final` 기준)
![Final TAM annotation](docs/figures/phase2_02_tam_subtype_revised_umap.png)

### 한계
- DEG는 세포 단위 Wilcoxon이라 p값이 환자 수준 효과를 반영하지 않는다 (pseudoreplication; Squair 2021 *Nat Commun*).
- hypergeometric은 유전자 간 독립을 가정하지만 같은 신호로 함께 움직이는 유전자가 있어 p값의 절대 크기는 과장될 수 있다.
- C1QC 상위 DEG에 해리 스트레스 관련 즉시초기유전자(EGR1, JUN, FOS)가 포함된다 (van den Brink 2017 *Nat Methods*).
- ISG15-associated TAM은 261 cells로 작다.
---

## Phase 2a-3. Sample-level TAM composition & TME 구성 분석

`tam_subtype_final` 기준으로 sample별 TAM composition을, `broad_celltype` 기준으로 전체 TME composition을 계산하고, 각 sample의 조직(tumor/blood)과 환자 정보에 매핑하여 비교하였다.
annotation 이후의 비율 계산이므로 이 단계에서 새로운 상태가 발견되지는 않으며, 목적은 정의된 subtype이 sample과 환자에 따라 어떻게 분포하는지 확인하는 것이다.

**blood 샘플 (negative control)**
- blood 샘플 8개(p1b1–3, p2b1, p3b1, p4b1, p6b1, p7b1)는 broad 수준에서 Neutrophil-like와 NK cell이 두드러지고 Mono/Macro/DC(0–15개)와 Unresolved(2–9개)가 거의 없었으며, macrophage subset에 들어온 소수의 세포는 98–100%가 FCN1+ monocyte-like였다.
- annotation에는 조직 정보를 쓰지 않았으므로, 이는 broad lineage annotation이 tumor/blood 차이와 일관됨을 보여주는 독립적인 확인이다. blood 샘플은 TME가 아니므로 TAM composition 해석에서 제외한다.
- FCN1+ monocyte-like 1,061개 중 blood 유래는 약 27%이고, 나머지는 tumor 샘플에서 관찰되었다.

**tumor 샘플: 환자 간 차이**
- tumor 샘플은 환자 7명(p1–p7)에서 18개이며, 같은 환자의 샘플끼리는 broad composition과 TAM composition이 거의 같았다. 따라서 샘플 간 차이의 대부분은 환자 간 차이다.
- broad 구성: p3는 B cell 비중이 높았고, p7은 Mono/Macro/DC·Mixed myeloid 비중이 높았다.
- TAM 구성: C1QC-associated TAM이 대부분 환자에서 가장 많았고, p1은 SPP1-associated TAM이 비슷하거나 약간 높았다. ISG15-associated TAM은 p4에서만 약 20%였고 나머지 환자는 2–10%였다. C1QC/SPP1 mixed-program candidate(= FABP4⁺ tMac7-like, 2a-2 참고)는 환자별로 약 1–10%였다.
- p2 tumor 샘플 2개는 macrophage가 12, 13개뿐이라 비율 해석에서 제외한다.

![Overall TME Broad Cell-Type Composition](docs/figures/phase2_03_overall_tme_broad_celltype_composition_plot.png)
![TAM Subtype Composition Stacked Bar Plot](docs/figures/phase2_03_tam_subtype_composition_stackedbarplot.png)
(두 그림 모두 blood 샘플을 포함한 26개 sample 기준)

**한계와 다음 단계로의 연결**
- **독립 단위:** 독립 단위는 tumor 샘플이 아니라 환자(유효 6명: p1, p3–p7)다. 이 composition을 입력으로 하는 Phase 2c 상관 분석에서 이 문제를 함께 다룬다.
- **분모 문제:** broad 비율의 분모에 Unresolved(종양·상피세포 포함)가 들어 있어, 종양세포가 많은 샘플은 면역세포 비율이 낮게 보일 수 있다. 같은 종류의 문제(비율·양이 분모에 따라 흔들림)는 Phase 2c(비율 간 상관)와 Phase 3(spot 단위 TAM 양이 대식세포 밀도에 따라 함께 변함)에서도 나타나며, Limitations에서 함께 정리한다.
- **시각적 비교:** broad composition과 TAM composition의 대응은 그림으로 비교한 것이며, 통계적 관계는 Phase 2c에서 검정한다.
- **임상 정보 없음:** 생존, 치료 반응 정보가 없어 예후와 연결할 수 없다.

---

## Phase 2b. Pan-cancer TAM subtype validation (Data — GSE154763, 8개 암종)

 GSE154763은 이미 myeloid cell subset과 MajorCluster annotation이 제공된 pan-cancer datset이다.  
따라서 본 단계에서는 raw count 기반 QC, normalization, clustering을 새로 수행하지 않고, 제공된 normalized expression matrix와 cell type annotation을 활용하였다.

 MajorCluster label에 포함된 C1QC, SPP1, ISG15 keyword를 기준으로 macrophage subtype을 매핑한 뒤, 암종별 TAM subtype composition을 비교하였다.  
따라서 Phase 2b는 de novo subtype discovery가 아니라, 외부 annotation을 이용한 pan-cancer composition extension으로 해석하였다.

### A. Annotation-based strict subtype

**암종별 TAM subtype 구성 비율 (%):**
본 비율은 전체 cell 대비 비율이 아니라, 각 암종의 macrophage population 내부에서 C1QC+ TAM, SPP1+ TAM, ISG15+ TAM, Other Macrophage가 차지하는 비율이다.

**Stacked bar Plot 주요 결과**
- LYM: ISG15+ TAM 90.1% - 다른 암종과 뚜렷하게 구분
- MYE, PAAD: C1QC+ TAM 우세
- OV-FTC, PAAD: C1QC+ + SPP1+ 공존
- ESCA, KIDNEY: Other Macrophage 비중 높음
- THCA, UCEC: 세 subtype + Other 모두 관찰

![TAM_composition_Stacked_bar_Plot](docs/figures/phase2_04_tam_subtype_composition_by_cancertype_plot.png)

**UpSet Plot 주요 결과**
- C1QC+ TAM - 8개 암종 전부 존재 (보편적 패턴)
- SPP1+ TAM - 4개 암종에만 존재 (OV-FTC, PAAD, THCA, UCEC)
- ISG15+ TAM - 3개 암종에만 존재 (LYM 90.1%, THCA, UCEC)

![TAM_composition_UpSet Plot](docs/figures/phase2_04_tam_subtype_composition_by_cancertype_upsetplot.png)

### B. Marker score-based validation
Annotation-based strict subtype 분석은 기존 MajorCluster의 이름에 의존한다.  
따라서 cluster 이름에는 C1QC/SPP1/ISG15가 없지만, marker expression상 특정 subtype과 유사한 cluster가 있을 수 있다.

이를 확인하기 위해 C1QC_score, SPP1_score, ISG15_score를 계산하여 기존 annotation과 marker expression 경향이 일치하는지 검증하였다.

**Cancer-level subtype score violin 주요 결과**

![C1QC_score_by_Cancer_Type](docs/figures/phase2_04_c1qc_scorebycancertype.png)
![SPP1_score_by_Cancer_Type](docs/figures/phase2_04_spp1_scorebycancertype.png)
![ISG15_score_by_Cancer_Type](docs/figures/phase2_04_isg15_scorebycancertype.png)

score경향은 대체로 annotation과 일치했고 A의 subtype 매핑을 뒷받침하였다.
> 본 분석은 탐색적(exploratory) 분석으로, threshold(score > 0) 기준에 따라 결과가 달라질 수 있다. Annotation-based strict subtype과 동일한 수준의 확정적 결론으로 해석하지 않는다.

---

## Phase 2c. Sample-level Immune Ecosystem 상관 분석 (Data — GSE127465)

Phase 2a에서는 macrophage/TAM subset 내부의 subtype을, Phase 2b에서는 pan-cancer 코호트에서의 재현성을 확인하였다. Phase 2c에서는 질문을 sample level로 확장하여, **sample별 TAM/myeloid subtype composition 차이가 전체 TME broad immune cell composition과 통계적으로 연결되는지**를 검증하였다.

**분석 대상 및 방법**
- 26개 sample 중 blood 샘플 8개(4, 5, 6, 9, 13, 17, 22, 25)와 canonical TAM이 각각 8개 9개인 sample(7, 8)을 추가로 제외하여 **최종 16개 sample**을 상관분석 대상으로 사용하였다.
- TAM/myeloid subtype 5종(C1QC-/SPP1-/ISG15-associated TAM, mixed-program candidate, FCN1+ inflammatory myeloid) × broad immune cell type 7종(B cell, T cell, NK cell, Neutrophil-like, Mixed T/neutrophil-like, Mono/Macro/DC, Mixed myeloid) = **35개 조합**에 대해 **Spearman correlation**을 계산하였다. `Unresolved` population은 계산에서 제외하였다.
- 표본 수(n=16)가 정규분포 가정에 불안정하므로, sample label을 10,000회 무작위 순열(random_state=42)하여 **permutation test**로 empirical p-value를 산출하였다.
- 35개 조합 전체에 대해 **Benjamini–Hochberg FDR correction**을 적용하였다.

**FDR 보정 후 유의한 결과 (전부 ISG15-associated TAM에서만 관찰됨):**

| 면역세포 | Spearman r | p (permutation) | q (FDR) |
|---|---|---|---|
| T | 0.835 | < 0.001 | 0.0035 |
| Mixed T/neutrophil | 0.818 | 0.0003 | 0.0052 |
| Neutrophil | −0.718 | 0.0015 | 0.0175 |
| NK | 0.706 | 0.0025 | 0.0219 |

C1QC-associated TAM(vs B cell, r=0.538 / vs NK cell, r=-0.506), SPP1-associated TAM(vs Mixed myeloid, r=0.629 / vs Mono-Macro-DC, r=0.571 / vs T cell, r=-0.500), FCN1+ inflammatory myeloid(vs Mixed T/neutrophil-like, r=-0.632 / vs NK cell, r=-0.585)는 permutation test 기준으로는 p가 0.05이하인 유의한 결과로 보였으나 FDR 보정 후에는 모두 유의하지 않았다.

**Appendix. Leave-one-patient-out(LOPO)**
환자를 한 명씩 제외하고 35쌍의 Spearman r을 다시 계산하여 최종 결과가 특정 환자 한 명에 의해 만들어진 것인지 확인한다.  
| TAM | 면역세포 | 전체 r | p1 제외 | p3 제외 | p4 제외 | p5 제외 | p6 제외 | p7 제외 | 최소 \|r\| | 부호 유지 | q (FDR) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| ISG15 | Neutrophil | −0.718 | −0.629 | −0.692 | −0.681 | −0.965 | −0.714 | **−0.578** | 0.578 | ✓ | 0.018 |
| ISG15 | NK | 0.706 | 0.958 | 0.714 | **0.456** | 0.710 | 0.732 | 0.582 | 0.456 | ✓ | 0.022 |
| ISG15 | T | 0.835 | 0.951 | 0.868 | **0.709** | 0.837 | 0.754 | 0.758 | 0.709 | ✓ | 0.004 |
| ISG15 | Mixed T/neutrophil | 0.818 | 0.958 | 0.879 | **0.676** | 0.824 | 0.727 | 0.727 | 0.676 | ✓ | 0.005 |

굵은 글씨: 해당 쌍에서 |r|이 가장 크게 줄어든 환자 제외 조건. p2는 분석 대상에서 이미 제외되어 열이 없다.
- SPP1xT에서 SPP1 우세 sample이 p1에 4개가 몰려있어서 p1 의존성을 확인하였는데 p1을 제외했을 때 가장 크게 약해졌으나 어떤 환자를 제외해도 음의 상관이 유지되었다. 따라서 이 관계는 p1에 부분적으로 의존하나 p1만으로 만들어진 것은 아니며, FDR을 통과하지 못했으므로 방향 경향으로만 해석한다.  
- ISG15 × T / NK / Mixed T/neutrophil / Neutrophil (FDR 통과 4쌍)에서 6명 중 어떤 환자를 제외해도 4쌍 모두 상관 방향이 유지되었다. 따라서 FDR 결과는 특정 환자 한 명에 의해 만들어진 것이 아니다.

**한계**
LOPO는 단일 환자 의존성만 확인하기에 독립 단위가 환자 6명이라는 근본 한계는 해결하지 못한다.  

![Spearman Correlation Heatmap](docs/figures/phase2_05_spearmen_correction_tam_subtype_proportion_and_broad_immune_ecosystem.png)
![Selected TAM Subtype vs Immune Ecosystem Scatter Plots](docs/figures/phase2_05_Selected_TAM_subtype_proportion_vs_broad_immune_ecosystem_proportion.png)

---

# Methodology

```
## Methodology

Phase 1 — 전처리 & Cell-type annotation
  GSE127465 → QC/Norm/HVG/PCA/Harmony/UMAP/Leiden
  → Broad annotation (Fig 1E marker) → MoMøDC 후보 추출
  → Fig 5B score로 재정제 → Mac_like 확정

     ▼

Phase 2a — TAM subtype 정의 & 검증 (GSE127465)
  Mac_like 재클러스터링 → gene-set score로 초기 annotation
  → DEG-A (vs-rest, S3 signature 검증) → 최종 annotation
  → DEG-B (canonical state pairwise 직접 비교)
  → sample별 / 전체 TME 조성 분석

     ▼

Phase 2b — Pan-cancer 재현 (GSE154763, 8개 암종)
  외부 annotation 매핑 → 암종별 조성 비교
  → marker score 교차검증 (exploratory)

     ▼

Phase 2c — Sample-level immune ecosystem (GSE127465)
  TAM subtype × broad immune 조성 상관
  → Spearman → permutation(10k) → BH-FDR

     ▼

Phase 3 — Spatial niche 분석 (De Zuani NSCLC Visium)  [예정]
  Visium QC → scRNA reference 기반 cell2location deconvolution
  → C1QC/SPP1 TAM의 spatial distribution 추정
  → 주변 조성·neighborhood 비교 → niche 해석
```
---

# Data
이 프로젝트는 GEO 공개 데이터를 사용합니다.

| 소스 | 데이터셋 | 내용 | Phase |
|------|----------|------|-------|
| GEO (NCBI) | GSE127465 | 폐암 tumor-infiltrating immune cells scRNA-seq | Phase 1~2a, 2c |
| GEO (NCBI) | GSE154763 | 8개 암종 골수계 세포 pan-cancer atlas (Set 1) | Phase 2b |
| GEO (NCBI) | GSE131907 | 폐선암 LUAD (~208k cells) | Phase 2b (optional) |
| GEO (NCBI) | GSE122960 | 정상 폐 (Healthy lung) | Phase 2b (optional) |
| ArrayExpress (EBI) | E-MTAB-13530 | NSCLC Visium (De Zuani 2024); 40 sections 중 **tumor 20 sections 사용** | Phase 3 |
| ArrayExpress (EBI) | E-MTAB-13526 | NSCLC scRNA-seq (De Zuani et al. 2024, spatial과 matched) | Phase 3 (optional) |

## GSE127465 다운로드 방법
1. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127465 접속
2. 아래 파일 다운로드:
   - GSE127465_RAW.tar
3. 압축 풀고 dataset/raw 폴더에 위치

## GSE154763 다운로드 방법
1. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154763 접속
2. 아래 파일 다운로드:
   - ESCA, KIDNEY, LYM, MYE, OV-FTC, PAAD, THCA, UCEC
   - 각각 metadata + normalized_expression 쌍
3. 압축 풀고 dataset/phase2b 폴더에 위치

## E-MTAB-13530 다운로드 방법
1. https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13530 접속
   (GEO 아님 — EBI ArrayExpress/BioStudies)
2. 아래 파일 다운로드:
   - 각 섹션별 Space Ranger output
     (filtered feature-barcode matrix + spatial/ 좌표·scalefactors·H&E image)
   - ※ raw FASTQ는 받지 않음 (Space Ranger 재실행용, 불필요)
3. 압축 풀고 dataset/phase3 폴더에 위치

## E-MTAB-13526 다운로드 방법 (optional, cross-check용)
1. https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13526 접속
2. 아래 파일 다운로드:
   - scRNA-seq count matrix (De Zuani et al. 2024, spatial과 matched)
3. 압축 풀고 dataset/phase3_scrna 폴더에 위치

---

## Processed Data

중간/최종 처리 결과물(h5ad)은 용량 문제로 GitHub에 포함되지 않는다.
핵심 파일은 Google Drive에서 다운로드 가능하다. (링크: 추후 추가)

| 파일 | 내용 | Phase |
|------|------|-------|
| `GSE127465_tumor_reference.h5ad` | cell2location reference (28,560 cells / 17 types) | Phase 3-01 |
| `E-MTAB-13530_tumor_merged.h5ad` | Visium tumor sections 병합 (43,309 spots) | Phase 3a |
| `E-MTAB-13530_mapped.h5ad` | cell2location q05 abundance 매핑 결과 | Phase 3-02 |

나머지 중간 산출물은 노트북을 순서대로 실행하면 재현 가능하다.

---

# Pipeline Design

Phase 3에서는 분석 파이프라인을 `src/` 모듈로 분리하여 데이터셋 교체 시 파라미터 설정만으로 재실행 가능하도록 설계했다.
현재는 `utils/` 패키지로 경로 관리 및 validation helper를 모듈화하였다.

---

# Tech Stack

- Python - Scanpy, Harmony, pandas, matplotlib, seaborn, upsetplot
- Spatial analysis - Squidpy, cell2location
- Jupyter Notebook, google Colab

---

# Environment

## 기본 분석 환경 (Phase 1~3)
```bash
conda env create -f environment.yml
conda activate spatial
```

## cell2location 전용 환경 (Phase 3의 02_cell2location_deconvolution.ipynb)
```bash
conda env create -f environment_cell2loc.yml
conda activate cell2loc
pip install torch --index-url https://download.pytorch.org/whl/cu121
pip install cell2location[tutorials]
python -m ipykernel install --user --name cell2loc --display-name "Python (cell2loc)"
```

패키지 상세 내역: [docs/environment.md](docs/environment.md)

scvi-tools/torch가 scanpy·numpy 버전을 강하게 제약하므로 기본 환경과 분리하였다.  
torch CUDA 버전 및 cell2location 설치 방법은 `environment_cell2loc.yml` 상단 주석 참조.  
Phase 3 Step B (spatial mapping)는 로컬 RTX 4060 8GB VRAM 한계로 Google Colab Pro (A100)에서 실행하였다.

본 분석은 Windows 환경에서 재현성을 확인하였다.  
PCA, UMAP, Leiden 단계에는 `random_state=42`를 지정했으나, OS 및 패키지 버전 차이에 따라 결과가 일부 달라질 수 있다.  
동일 환경 내 재실행 시 결과가 일관적으로 재현되는지를 기준으로 삼았다. 

---

## Branch Strategy

| 브랜치 | 역할 |
|--------|------|
| main   | 최종 결과 |
| dev    | 개발 브랜치 |
| feature/* | 기능/실험 단위 |

---

## Commit Convention

| 타입 | 설명 |
|------|------|
| feat | 기능 추가 |
| analysis | 데이터 분석 |
| fix | 버그 수정 |
| refactor | 코드 개선 |
| wip | 실험 중 |

---
# Project Structure

```
scRNA-seq-Cancer-Immunology-Analysis/
├── README.md
├── environment.yml
├── .gitignore
├── docs/
│   ├── bioinformatics_concepts.md              ← 용어정리
│   ├── environment.md
│   ├── figures/                                ← README에 사용되는 최신 figure
│   │   └── bak/                                ← 이전 버전 figure (참고용 보관)
│   ├── raw_notion/                             ← Notion 원본 노트 백업 (phase0~3)
│   ├── refer/                                  ← 참조 논문 supplementary 자료 (Table S2, Figure 5B marker 등)
│   └── results/                                ← DEG signature overlap 등 분석 결과 csv
├── dataset/
│   └── raw/
│       └── GSE127465_RAW/                      ← GSE127465 raw tsv 파일들
├── phase0_basics/
│   ├── data/
│   │   └── pbmc3k_raw.h5ad
│   └── 01_pbmc_tutorial.ipynb                  ← Scanpy 기초 파이프라인 실습
├── phase1_scrna/
│   ├── 01_geo_pipeline.ipynb                   ← QC~Leiden + broad cell-type annotation
│   ├── 02_macrophage_input_construction.ipynb  ← Figure 5B 기반 MoMøDC 재정제 → Mac_like 추출
│   └── 03_troubleshooting_log.ipynb
├── phase2_analysis/
│   ├── 01_tam_subset.ipynb                     ← Mac_like 재클러스터링 + TAM subtype 초기 annotation (2a-1)
│   ├── 02_DEG_analysis.ipynb                   ← DEG-A/B 검증 + 최종 annotation (2a-2)
│   ├── 03_TME_composition.ipynb                ← 샘플별 / 전체 TME 구성 분석 (2a-3)
│   ├── 04_pancancer_TAM_validation.ipynb       ← pan-cancer annotation + marker score 검증 (2b)
│   ├── 05_immune_ecosystem.ipynb               ← sample-level immune ecosystem 상관 분석 (2c)
│   └── 06_troubleshooting_log.ipynb
├── utils/                                      ← 경로 관리 및 공통 helper 모듈
│   ├── paths.py
│   ├── report.py
│   └── sample_proportion_cal.py
└── phase3_project/                             ← 예정 (아래는 현재 skeleton 파일, Phase 3 착수 시 세부 노트북명으로 재구성 예정)
    ├── 01_preprocessing.ipynb
    ├── 02_clustering_annotation.ipynb
    ├── 03_TME_analysis.ipynb
    ├── 04_DEG_visualization.ipynb
    ├── src/
    │   ├── preprocess.py
    │   ├── clustering.py
    │   ├── annotation.py
    │   └── visualization.py
    └── results/
        └── figures/
```
---
# References

## Primary literature

**Phase 1 — reference scRNA-seq (GSE127465)**
Zilionis R, Engblom C, Pfirschke C, et al. *Single-cell transcriptomics of human and mouse lung cancers reveals conserved myeloid populations across individuals and species.* Immunity. 2019;50(5):1317–1334.
- Phase 1 broad annotation: Figure 1E lineage marker (CD19/CD3E/NCR1/CSF1R/CSF3R/LILRA4)
- Phase 1 MoMøDC 재정제: Figure 5B reference state score (hMac1–9, hMonoDC, hMono1–3)
- Phase 3 비면역 라벨 복원: 저자 cell metadata의 Major cell type (docs/refer/ 내 supplementary 자료 참조)

**Phase 2 — TAM subtype 정의 앵커**
Nguyen TDT, Lee AJ, Park HJ, et al. *Pan-Cancer Single-Cell RNA Sequencing Analysis Refines Multi-Origin Monocyte and Macrophage Lineages.* Cancer Immunol Res. 2026;14:350–366.
- Supplementary Table S3 (DEGs of myeloid subtypes): C1QC / SPP1 / ISG15 TAM subtype marker set
- Phase 2b pan-cancer 검증: 앵커 논문이 Set 1으로 사용한 GSE154763(8개 암종 myeloid)을 동일하게 사용하고, [전처리 / 분석 방식]을 참조

**Phase 2b — pan-cancer 데이터 출처**
Cheng S, Li Z, Gao R, et al. *A pan-cancer single-cell transcriptional atlas of tumor infiltrating myeloid cells.* Cell. 2021;184(3):792–809.e23. (GSE154763)

**Phase 3 — spatial 원논문 (E-MTAB-13530 / E-MTAB-13526)**
De Zuani M, et al. *Single-cell and spatial transcriptomics analysis of non-small cell lung cancer.* Nat Commun. 2024. (PMC11116453)
- Visium spot QC (total UMI > 800), q05 abundance, cell2location deconvolution 프로토콜 참조
- 본 프로젝트는 De Zuani의 자체 reference/명명축과 독립적으로, Nguyen(면역) + Zilionis(비면역) 기반 reference를 적용하여 동일 공간 생물학에 수렴하는지 검증

## Methods & tools
- Wolf FA, et al. *SCANPY: large-scale single-cell gene expression data analysis.* Genome Biol. 2018.
- Korsunsky I, et al. *Fast, sensitive and accurate integration of single-cell data with Harmony.* Nat Methods. 2019.
- Kleshchevnikov V, et al. *Cell2location maps fine-grained cell types in spatial transcriptomics.* Nat Biotechnol. 2022. (Phase 3 예정)
- Palla G, et al. *Squidpy: a scalable framework for spatial omics analysis.* Nat Methods. 2022. (Phase 3 예정)

## Supporting / Interpretive references
- Chu X, Zhang Y, Cheng S. Heterogeneity of tumor-infiltrating myeloid cells in era of single-cell genomics. Chin J Cancer Res. 2022;34(6):543–553.
- Cheng S, Li Z, Gao R, et al. A pan-cancer single-cell transcriptional atlas of tumor infiltrating myeloid cells. Cell. 2021;184(3):792–809.
