# scRNA-seq Cancer Immunology Analysis

Single-cell RNA sequencing pipeline for reproducible macrophage-associated immune state characterization in lung cancer tumor microenvironment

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

## Phase 1: GEO 데이터 전처리 및 Cell-Type Annotation

GSE127465(폐암 tumor-infiltrating immune cells, 26 samples, 44,860 cells)를 QC → normalization → HVG selection → PCA → Harmony batch correction → UMAP → Leiden clustering(resolution=0.5, n_pcs=17, `random_state=42`)까지 처리한 뒤, 2단계로 myeloid identity를 정제하였다.

### 1) Broad cell-type annotation
원 논문 Figure 1E의 lineage marker(B cell: `CD19`, T cell: `CD3E`, NK cell: `NCR1`, Mono/Macrophage/DC: `CSF1R`, Neutrophil: `CSF3R`, pDC: `LILRA4`)를 이용해 coarse cluster를 broad cell type으로 annotation하였다.  
일부 cluster는 서로 다른 lineage marker signal이 함께 관찰되어 단일 lineage로 강제 분류하지 않고 `Mixed myeloid`(CSF1R 중심 + 일부 CSF3R/LILRA4), `Mixed T/neutrophil-like`(CD3E + CSF3R)로 별도 유지하였다.

전체 세포 분포: T cell 10,773 / Neutrophil-like 7,159 / Unresolved 6,565 / Mono/Macro/DC 4,803 / Mixed myeloid 4,766 / B cell 4,591 / Mixed T/neutrophil-like 4,060 / NK cell 2,143

![Phase1 Broad Cell-Type Annotation](docs/figures/phase1_broad_celltype_annotation.png)

### 2) MoMøDC candidate 재정제 (Mac_like 추출)
Broad annotation의 목적은 macrophage를 바로 확정하는 것이 아니라, monocyte–macrophage–DC axis에 속할 가능성이 있는 candidate cluster(Leiden 1, 2, 3, 13)를 다음 refinement 단계로 전달하는 것이다.  
해당 candidate를 별도로 subsetting하여 재클러스터링(resolution 0.3/0.5/0.7 비교 후 0.7 선택)한 뒤, 데이터의 원 논문 Figure 5B reference state(hMono1–3, hMonoDC, hMac1–9, hMacCyc) score를 계산하여 `Mono_like` / `Mac_like` / `MonoDC_like`로 세분화하였다.  
이 중 `Mac_like`로 분류된 세포만 Phase 2 TAM subtype 분석의 input(`mac_input`)으로 사용하였다.

![Phase1 MoMoDC Refinement](docs/figures/phase1_momdc_celltype_annotation.png)
![Figure5B Reference State Score Dotplot](docs/figures/phase1_cluster_Figure5B_marker_dotplot.png)

---

# Phase 2: Macrophage-Associated Immune State Analysis

본 분석은 Nguyen et al. (Cancer Immunol Res, 2026)에서 보고된 pan-cancer macrophage lineage 분류 체계를 참조하여,  
GSE127465 폐암 데이터에서 C1QC-, SPP1-, ISG15-associated TAM program의 전사적 특징을 탐색하고 별도 pan-cancer 데이터에서 관련 macrophage state distribution을 비교하였다.

> Reference: Nguyen TDT et al., Cancer Immunol Res 2026;14:350–66  
> Corresponding authors: Inkyung Jung (KAIST), Woong-Yang Park

### Pipeline Correction Note
Phase 2 분석 중 `adata.raw`가 HVG selection 이후 시점에 백업되어, DEG 분석에 사용된 expression matrix의 gene coverage가 의도치 않게 축소된 상태였음을 확인하였다.
이를 수정하여 log-normalization 단계의 전체 gene(41,861개)을 보존한 matrix(`use_raw=True`) 기준으로 DEG 분석을 재실행하였으며, 본 README의 수치는 수정 후 결과를 반영한다.
수정 전후 결과 비교는 [phase1_scrna/03_troubleshooting_log.ipynb](phase1_scrna/03_troubleshooting_log.ipynb), [phase2_analysis/06_troubleshooting_log.ipynb](phase2_analysis/06_troubleshooting_log.ipynb)에 기록되어 있다.

---

### 초기 TAM subtype calling (Phase 2a-1)

Phase 1에서 정제된 `Mac_like` 세포(4,965 cells)만을 대상으로 HVG/PCA/Harmony/neighbors/UMAP/Leiden을 다시 수행하였다. 전체 데이터 임베딩에서는 TAM subtype 신호가 major lineage 분산에 묻히기 때문이다.  
Leiden resolution은 0.1~0.7 구간에서 silhouette score를 기준으로 비교하였으며(0.1이 가장 높지만 2개 cluster로 과도하게 coarse), fragmentation과의 균형을 고려하여 **resolution 0.4(8개 cluster)** 를 최종 선택하였다.

논문 Supplementary Table S3 marker set 기반 gene-set score(C1QC_associated, Resting C1QC, Activated C1QC, SPP1_associated, ISG15/interferon)를 계산하고, score 절대값이 아닌 **cluster 간 rank 비교**로 각 cluster를 subtype에 매핑하였다.

![Phase2a Initial TAM Subtype Dotplot](docs/figures/phase2_tam_subtype_dotplot.png)
![Phase2a Initial TAM Subtype Annotation](docs/figures/phase2_tam_subtype_annotation.png)

---
## 재현 결과 (Phase 2a-2 — GSE127465 폐암)

### DEG 기반 검증 및 최종 annotation (DEG-A)

각 cluster의 top 50 DEG(Wilcoxon, vs-rest)와 논문 Supplementary Table S3의 TAM subtype-specific DEG signature(subtype별 top 25 유전자) 간 overlap을 계산하여 초기 annotation을 검증하였다.

| Subtype | Best-matched paper signature | Overlap | Ratio | 대표 유전자 |
|---|---|---:|---:|---|
| C1QC-associated TAM | Activated C1QC+ TAMs | 14 / 25 | 56.0% | SELENOP, PLTP, FOLR2, APOE, SLC40A1, C1QA, LGMN, C1QB |
| SPP1-associated TAM | SPP1+ TAMs | 8 / 25 | 32.0% | SPP1, CLEC5A, RGCC, FBP1, FABP5, CSTB, C15orf48, CD9 |
| ISG15-associated TAM | ISG15+ TAMs | 15 / 25 | 60.0% | CXCL10, CXCL11, CXCL9, GBP1, IDO1, GBP5, GBP4, CD40 |
| C1QC/SPP1 mixed-program TAM candidate | SPP1+ TAMs (약한 overlap) | 3 / 25 | 12.0% | MARCO, FN1, INHBA |
| FCN1+ monocyte-like / inflammatory myeloid population | — (no matched signature) | 0 / 25 | 0.0% | FCN1, S100A12, CFP, CX3CR1, LYZ, SELL, S100A8 |

이 검증 과정에서 두 population이 재해석되었다.
- 초기 `Unresolved TAM-like` cluster는 4종 reference signature 어디와도 overlap이 없었으며, 대표 DEG(FCN1, S100A12, CFP, CX3CR1, SELL, S100A8)가 monocyte-like/inflammatory myeloid 특성을 명확히 보여 **`FCN1+ monocyte-like / inflammatory myeloid population`** 으로 최종 명명하고, 이후 canonical TAM 비교 대상에서 제외하였다.
- 초기 `ISG15-associated TAM candidate`는 ISG15+ TAM reference와 60.0%의 높은 overlap을 보여 candidate 표기를 제거하고 **`ISG15-associated TAM`으로 최종 확정**하였다. 단일 폐암 데이터(GSE127465) 내에서도 refined `Mac_like` subset 재클러스터링 후에는 ISG15-associated TAM이 독립 cluster로 명확하게 분리되었으며(위 초기 annotation 단계 기준), pan-cancer 데이터(GSE154763)에서도 별도로 재현을 확인하였다(Phase 2b).

(overlap 수치는 [docs/results/tam_signature_overlap_best.csv](docs/results/tam_signature_overlap_best.csv), [tam_signature_overlap_all.csv](docs/results/tam_signature_overlap_all.csv)에 근거)

![Phase2a-2 Final TAM Signature Dotplot](docs/figures/phase2_02_tam_subtype_signature_dotplot.png)
![Phase2a-2 Final TAM Annotation](docs/figures/phase2_02_tam_subtype_final_annotation.png)

C1QC-associated TAM, SPP1-associated TAM, ISG15-associated TAM이 동일한 TAM subset 내에서 직접 비교했을 때도 서로 구별되는 transcriptional program을 보이는지 검증한다.  
분석 대상은 위 세개의 cannonical state로 제한하고 C1QC/SPP1 mixed-program TAM과 FCN1+ monocyte-like / inflammatory myeloid population은 canonical TAM state 간 차이를 명확히 보기 위해 제외하였다.

### Canonical TAM state 간 직접 비교 (DEG-B)

C1QC-associated TAM, SPP1-associated TAM, ISG15-associated TAM(mixed-program candidate 및 FCN1+ population 제외) 3개 canonical state를 pairwise로 직접 비교(Wilcoxon)하여, vs-rest DEG(DEG-A)에서 확인된 transcriptional 차이가 직접 비교에서도 유지되는지 검증하였다.

| Comparison | Reference signature | Overlap | Ratio |
|---|---|---:|---:|
| C1QC-associated TAM > SPP1-associated TAM | Resting C1QC+ TAMs | 12 / 25 | 48.0% |
| SPP1-associated TAM > C1QC-associated TAM | SPP1+ TAMs | 8 / 25 | 32.0% |
| C1QC-associated TAM > ISG15-associated TAM | Activated C1QC+ TAMs | 9 / 25 | 36.0% |
| ISG15-associated TAM > C1QC-associated TAM | ISG15+ TAMs | 15 / 25 | 60.0% |
| SPP1-associated TAM > ISG15-associated TAM | SPP1+ TAMs | 11 / 25 | 44.0% |
| ISG15-associated TAM > SPP1-associated TAM | ISG15+ TAMs | 10 / 25 | 40.0% |

3개 canonical TAM state는 pairwise 직접 비교에서도 각자의 reference signature와 가장 높은 overlap을 보여, vs-rest 기준으로 확인된 transcriptional 분리가 직접 비교에서도 유지됨을 확인하였다.

![DEG-B Direct Comparison Heatmap](docs/figures/phase2_02_Canonical_TAM_state_direct_comparison_heatmap.png)
![DEG-B Direct Comparison Barplot](docs/figures/phase2_02_Canonical_TAM_state_direct_comparison_barplot.png)

---

### Final annotation summary

| 최종 subtype (`tam_subtype_final`) | 특징 | 세포 수 | 비율 |
|---|---|---:|---:|
| C1QC-associated TAM | Activated C1QC+ TAM signature와 가장 높은 overlap(56.0%) | 2,012 | 40.52% |
| SPP1-associated TAM | SPP1+ TAM signature 재현(32.0%) | 1,358 | 27.35% |
| FCN1+ monocyte-like / inflammatory myeloid population | 4종 reference TAM signature 모두 overlap 없음(0%), monocyte-like/inflammatory 특성 | 1,061 | 21.37% |
| C1QC/SPP1 mixed-program TAM candidate | 두 axis가 약하게 혼재, 특정 signature와 강한 overlap 없음 | 273 | 5.50% |
| ISG15-associated TAM | ISG15+ TAM signature와 가장 높은 overlap(60.0%); 단일 NSCLC 데이터에서도 독립 cluster로 분리 확인 | 261 | 5.26% |

(총 4,965 cells, Phase 1 `Mac_like` subset 기준. 기존 myeloid subset 전체가 아니라, MoMøDC refinement를 거친 macrophage-committed 세포만 포함하는 값으로 이전 버전과 모수 자체가 다르다.)

---

### Sample-level TAM composition & TME 구성 분석 (Phase 2a-3)

`tam_subtype_final` 기준으로 sample별 TAM composition을, `broad_celltype` 기준으로 전체 TME composition을 각각 계산하여 비교하였다.

- 대부분의 sample에서 C1QC-associated TAM이 가장 높은 비율로 관찰되었으며, sample 간 heterogeneity가 뚜렷하였다.
- **Myeloid-rich sample (23, 24)**: 전체 TME에서 Mono/Macro/DC + Mixed myeloid 비중이 높고, canonical TAM count도 가장 풍부하였다(sample 23: C1QC-associated TAM 365 / SPP1-associated TAM 209, sample 24: C1QC-associated TAM 350 / SPP1-associated TAM 189).
- **Neutrophil/inflammatory-dominant sample (4, 5, 6, 9, 13, 17, 22, 25)**: 전체 TME가 Neutrophil-like / Mixed T-neutrophil-like 중심이며, macrophage/myeloid 구획은 거의 전부 FCN1+ monocyte-like / inflammatory myeloid population으로 구성되어 canonical TAM이 사실상 관찰되지 않았다.
- **B cell-rich sample (10, 11, 12)**: 전체 TME는 B cell 우세하지만, macrophage 구획 내에서는 C1QC-associated TAM이 SPP1-associated TAM보다 우세하였다.
- **Mixed immune sample (18–21)**: T/B/myeloid가 함께 관찰되며, sample 18은 FCN1+ inflammatory myeloid도 canonical TAM과 함께 상당 비중 존재하였다.
- **Balanced sample (0–3)**: T cell + Mono/Macro/DC + Mixed myeloid가 균형 있게 관찰되며, C1QC-/SPP1-associated TAM이 모두 존재하였다.

이 결과는 sample 간 TAM subtype 차이가 macrophage subset 내부의 annotation 문제가 아니라 전체 TME immune composition의 차이와 연결되어 있음을 시사하며, 이 관계를 통계적으로 검증한 것이 아래 Phase 2c이다.

![Overall TME Broad Cell-Type Composition](docs/figures/phase2_03_overall_tme_broad_celltype_composition_plot.png)
![TAM Subtype Composition Stacked Bar Plot](docs/figures/phase2_03_tam_subtype_composition_stackedbarplot.png)

---

### Key observations (Phase 2a)

- C1QC-associated TAM은 Mac_like subset 전체의 40.52%로 가장 우세한 TAM state였다.
- SPP1-associated TAM은 27.35%로 두 번째로 많았으며, reference signature 25개 중 8개(32.0%)가 top 50 DEG에 재현되었다.
- FCN1+ monocyte-like / inflammatory myeloid population(21.37%)은 canonical TAM signature와 overlap이 전혀 없어, 이전 버전의 `Unresolved myeloid cluster`보다 명확한 생물학적 해석(monocyte-like/inflammatory)을 갖는 카테고리로 재정의되었다.
- ISG15-associated TAM(5.26%)은 candidate 단계를 거쳐 최종 확정되었으며, 이전에는 "단일 데이터에서 분리되지 않는다"고 기술했던 부분이 refined `Mac_like` subset에서는 독립 cluster로 분리됨을 확인하였다(재클러스터링 전 myeloid subset 전체에서는 여전히 분리가 어려웠음).
- 3개 canonical TAM state(C1QC-/SPP1-/ISG15-associated)는 vs-rest(DEG-A)와 pairwise 직접 비교(DEG-B) 모두에서 각자의 reference signature와 가장 높은 overlap을 유지하였다.
- sample 간 TAM composition heterogeneity는 macrophage subset 단독의 특성이 아니라 전체 TME immune ecosystem 차이와 맞물려 있었다(myeloid-rich / neutrophil-inflammatory-dominant / B cell-rich / mixed / balanced 5개 sample group).

---

## Pan-cancer TAM subtype validation (Phase 2b — GSE154763, 8개 암종)

 GSE154763은 이미 myeloid cell subset과 MajorCluster annotation이 제공된 pan-cancer datset이다.
따라서 본 단계에서는 raw count 기반 QC, normalization, clustering을 새로 수행하지 않고, 제공된 normalized expression matrix와 cell type annotation을 활용하였다.

 MajorCluster label에 포함된 C1QC, SPP1, ISG15 keyword를 기준으로 macrophage subtype을 매핑한 뒤, 암종별 TAM subtype composition을 비교하였다.
따라서 Phase 2b는 de novo subtype discovery가 아니라, 외부 annotation을 이용한 pan-cancer composition extension으로 해석하였다.

#### A. Annotation-based strict subtype

**암종별 TAM subtype 구성 비율 (%):**
본 비율은 전체 cell 대비 비율이 아니라, 각 암종의 macrophage population 내부에서 C1QC+ TAM, SPP1+ TAM, ISG15+ TAM, Other Macrophage가 차지하는 비율이다.
 
| tam_subtype | C1QC+ TAM | ISG15+ TAM | Other Macrophage | SPP1+ TAM | n_macrophages |
|---|---|---|---|---|---|
| ESCA |	22.8 |	0.0 |	77.2	| 0.0 |	4825 |
| KIDNEY |	17.5 |	0.0	| 82.5 |	0.0 |	8796 |
| LYM |	9.9 |	90.1 |	0.0 |	0.0 |	293 |
| MYE |	86.9 |	0.0 |	13.1	| 0.0	| 1156 |
| OV-FTC |	58.7	| 0.0 |	0.0	| 41.3 |	3278 |
| PAAD	| 74.2 |	0.0 |	0.0	| 25.8	| 1379 |
| THCA |	13.3	| 4.3 |	67.4	| 15.0 |	3326 |
| UCEC |	20.6 |	7.6 |	46.2	| 25.6 |	4194 |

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
- GSE127465 단일 폐암 코호트에서는 ISG15-associated population이 명확히 분리되지 않았으나, 별도 pan-cancer annotation 기반 분석에서는 ISG15 label을 포함한 macrophage population이 일부 암종에서 관찰되었다.  
 => 이는 코호트·암종·annotation 기준에 따라 ISG15-associated signal의 관찰 양상이 달라질 수 있음을 시사한다.  

![TAM_composition_UpSet Plot](docs/figures/phase2_04_tam_subtype_composition_by_cancertype_upsetplot.png)

### 최종 결과 분석
암종별 macrophage composition은 TAM subtype 구성에서 뚜렷한 차이를 보였다.

기존 MajorCluster annotation 기준에서 C1QC label을 포함한 macrophage population은 8개 암종 전체에서 관찰되었으, MYE(86.9%), PAAD(74.2%), OV-FTC(58.7%)에서 우세하였다. ISG15+ TAM은 LYM에서 90.1%로 압도적이었고, THCA·UCEC에서 소량 관찰되었다. SPP1+ TAM은 OV-FTC, PAAD, THCA, UCEC 4개 암종에서만 관찰되었으며, 나머지 암종에서는 strict annotation 기준으로 존재하지 않았다.

세 subtype이 모두 공존한 암종은 THCA와 UCEC였으며, C1QC+ TAM 단독으로만 나타난 암종은 ESCA, KIDNEY, MYE였다.

모든 암종의 macrophage heterogeneity를 C1QC/SPP1/ISG15 세 subtype만으로 설명하기는 어렵다.
본 단계는 제공 annotation과 normalized expression matrix에 기반한 exploratory composition anaysis이며, 암종 간 직접적인 biological effect 또는 clinical outcome 차이를 검정하는 분석으로 해석하지 않는다.

#### B. Marker score-based validation
Annotation-based strict subtype 분석은 기존 MajorCluster 이름에 의존한다.  
따라서 cluster 이름에는 C1QC/SPP1/ISG15가 없지만, marker expression상 특정 subtype과 유사한 cluster가 있을 수 있다.

이를 확인하기 위해 C1QC_score, SPP1_score, ISG15_score를 계산하여 기존 annotation과 marker expression 경향이 일치하는지 검증하였다.

**Cancer-level score tendency 확인**

| tam_subtype | C1QC_score | ISG15_score | SPP1_score |
|---|---|---|---|
| ESCA	| -0.484 |	-0.201	| 0.121 |
| KIDNEY |	0.716 |	-0.162	| -0.063 |
| LYM |	-0.683 |	-0.489	| 1.294 |
| MYE	| 0.449 |	-0.153	| 0.122 |
| OV-FTC |	0.859	| 0.379 |	-0.006 |
| PAAD |	0.744	| 0.695	| 0.068 |
| THCA	| -0.583 |	-0.363	| -0.001 |
| UCEC	| -0.601 |	-0.096	| 0.103 |

**Cancer-level subtype score violin 주요 결과**

![C1QC_score_by_Cancer_Type](docs/figures/phase2_04_c1qc_scorebycancertype.png)
![SPP1_score_by_Cancer_Type](docs/figures/phase2_04_spp1_scorebycancertype.png)
![ISG15_score_by_Cancer_Type](docs/figures/phase2_04_isg15_scorebycancertype.png)

**Optional: score-based marker program presence**

> 본 분석은 탐색적(exploratory) 분석으로, threshold(score > 0) 기준에 따라 결과가 달라질 수 있다. Annotation-based strict subtype과 동일한 수준의 확정적 결론으로 해석하지 않는다.

| tam_subtype | C1QC_score | ISG15_score | SPP1_score |
|---|---|---|---|
| ESCA |	False |	False	| True |
| KIDNEY |	True |	False	| False |
| LYM |	False |	False	| True |
| MYE	| True |	False	| True |
| OV-FTC |	True	| True |	False |
| PAAD |	True	| True	| True |
| THCA	| False |	False	| False |
| UCEC	| False |	False	| True |

(score-based UpSet plot은 현재 최신 figure로 재생성되지 않아 별도 이미지는 생략한다. 위 표의 해석은 [docs/figures/bak/phase2b_score_based_TAM_marker_upset_plot.png]에서 확인 가능하다.)

---

### 다암종 확장을 넘어: Sample-level Immune Ecosystem 상관 분석 (Phase 2c — GSE127465)

Phase 2a에서는 macrophage/TAM subset 내부의 subtype을, Phase 2b에서는 pan-cancer 코호트에서의 재현성을 확인하였다. Phase 2c에서는 질문을 sample level로 확장하여, **sample별 TAM/myeloid subtype composition 차이가 전체 TME broad immune cell composition과 통계적으로 연결되는지**를 검증하였다.

**분석 대상 및 방법**
- 26개 sample 중 canonical TAM이 거의 관찰되지 않거나(sample 4, 5, 9, 13, 17, 22, 25) macrophage/myeloid 구획이 대부분 FCN1+ inflammatory myeloid로 구성된 sample(6, 9), macrophage/myeloid cell count가 너무 적은 sample(13, 17, 22)을 제외하여 **18개 valid sample**을 정의하였다.
- 여기에 macrophage/myeloid cell count가 30 미만인 sample(7, 8)을 추가로 제외하여 **최종 16개 sample**을 상관분석 대상으로 사용하였다.
- TAM/myeloid subtype 5종(C1QC-/SPP1-/ISG15-associated TAM, mixed-program candidate, FCN1+ inflammatory myeloid) × broad immune cell type 7종(B cell, T cell, NK cell, Neutrophil-like, Mixed T/neutrophil-like, Mono/Macro/DC, Mixed myeloid) = **35개 조합**에 대해 **Spearman correlation**을 계산하였다. `Unresolved` population은 계산에서 제외하였다.
- 표본 수(n=16)가 정규분포 가정에 불안정하므로, sample label을 10,000회 무작위 순열(random_state=42)하여 **permutation test**로 empirical p-value를 산출하였다.
- 35개 조합 전체에 대해 **Benjamini–Hochberg FDR correction**을 적용하였다.

**FDR 보정 후 유의한 결과 (전부 ISG15-associated TAM에서만 관찰됨):**

| TAM/myeloid subtype | Broad immune type | r (Spearman) | p_permutation | q (FDR) |
|---|---|---:|---:|---:|
| ISG15-associated TAM | T cell | 0.835 | 0.0001 | 0.0035 |
| ISG15-associated TAM | Mixed T/neutrophil-like | 0.818 | 0.0003 | 0.0052 |
| ISG15-associated TAM | NK cell | 0.706 | 0.0025 | 0.0219 |
| ISG15-associated TAM | Neutrophil-like | -0.718 | 0.0015 | 0.0175 |

C1QC-associated TAM(vs B cell, r=0.538 / vs NK cell, r=-0.506), SPP1-associated TAM(vs Mixed myeloid, r=0.629 / vs Mono-Macro-DC, r=0.571 / vs T cell, r=-0.500), FCN1+ inflammatory myeloid(vs Mixed T/neutrophil-like, r=-0.632 / vs NK cell, r=-0.585), mixed-program candidate(vs Mixed T/neutrophil-like, r=0.474 / vs NK cell, r=0.465)는 permutation test 기준으로는 nominal association을 보였으나 FDR 보정 후에는 모두 유의하지 않았다.

**해석**: ISG15-associated TAM 비율이 높은 sample은 T cell·NK cell·Mixed T/neutrophil-like 비율이 높고 Neutrophil-like 비율이 낮은 lymphoid/NK/T cell 중심의 immune ecosystem을 보였다. 이는 ISG15-associated TAM이 단순한 myeloid-rich state가 아니라 특정 면역 생태계 niche와 연관될 가능성을 시사한다.  
본 분석은 n=16의 exploratory sample-level analysis이며, TAM subtype proportion과 Mono/Macro/DC·Mixed myeloid proportion은 완전히 독립적인 변수가 아니므로(compositional dependency) 관찰된 상관은 직접적인 cell-cell interaction이 아닌 co-enrichment/composition shift로 보수적으로 해석하였다. 확정적 결론이 아닌 external cohort 및 Phase 3 spatial analysis에서 검증할 hypothesis-generating signal로 간주한다.

![Spearman Correlation Heatmap](docs/figures/phase2_05_spearmen_correction_tam_subtype_proportion_and_broad_immune_ecosystem.png)
![Selected TAM Subtype vs Immune Ecosystem Scatter Plots](docs/figures/phase2_05_Selected_TAM_subtype_proportion_vs_broad_immune_ecosystem_proportion.png)

### 결과 분석
암종별 macrophage population에서 C1QC-, SPP1-, ISG16-associated marker program score가 양성으로 관찰된 조합을 Upset plot으로 요약하였다. 각 막대는 특정 score-positive 조합을 보인 암종의 수를 의미한다.

---

## Phase 2c. Sample-level Immune Ecosystem Analysis

 해당 단계의 목적은 sample별 TAM subtype composition 차이가 전체 TME immune cell composition과 어떻게 연결되는지를 확인하는 것이다.
 그리고 두가지의 데이터를 모두 사용한다.
 - Phase 1 전체 Broard celltype annotation
 - Phase 2a Macrophage subset+ tam_subtype_final

### 분석 한계 (사전 명시)
- GSE127465 유효 샘플: 전체 26로 제한적이므로 통계적 검정은 충분한 파워를 갖기 어렵다.   
- 따라서 p-value 중심의 결론보다는 composition pattern 시각화와 immune ecosystem 차이를 탐색하는것에 가중치를 둔다.  
- Mixed myeloid 및 Mixed T/neutrophil-like cluster는 현재 resolution에서 서로 다른 lineage marker signal이 함께 관찰된 cluster이므로, 단일 세포군으로 과해석하지 않았다.

**<Sample-level TAM dominant type 결정>**

| Sample | Canonical TAM total | Canonical TAM dominant | Mac n | C1QC-associated TAM proportion | SPP1-associated TAM proportion | ISG15-associated TAM proportion |
|---:|---:|---|---:|---:|---:|---:|
| 0 | 337 | SPP1-associated TAM | 423 | 0.439169 | 0.486647 | 0.074184 |
| 1 | 358 | SPP1-associated TAM | 466 | 0.449721 | 0.486034 | 0.064246 |
| 2 | 150 | SPP1-associated TAM | 178 | 0.433333 | 0.526667 | 0.040000 |
| 3 | 187 | SPP1-associated TAM | 231 | 0.417112 | 0.524064 | 0.058824 |
| 4 | 0 | No canonical TAM | 38 | — | — | — |
| 5 | 0 | No canonical TAM | 54 | — | — | — |
| 6 | 1 | SPP1-associated TAM | 81 | 0.000000 | 1.000000 | 0.000000 |
| 7 | 8 | SPP1-associated TAM | 12 | 0.375000 | 0.625000 | 0.000000 |
| 8 | 9 | SPP1-associated TAM | 13 | 0.333333 | 0.666667 | 0.000000 |
| 9 | 1 | SPP1-associated TAM | 64 | 0.000000 | 1.000000 | 0.000000 |
| 10 | 111 | C1QC-associated TAM | 146 | 0.648649 | 0.297297 | 0.054054 |
| 11 | 131 | C1QC-associated TAM | 162 | 0.694656 | 0.244275 | 0.061069 |
| 12 | 157 | C1QC-associated TAM | 195 | 0.649682 | 0.286624 | 0.063694 |
| 13 | 0 | No canonical TAM | 5 | — | — | — |
| 14 | 80 | C1QC-associated TAM | 96 | 0.462500 | 0.275000 | 0.262500 |
| 15 | 88 | C1QC-associated TAM | 111 | 0.477273 | 0.238636 | 0.284091 |
| 16 | 92 | C1QC-associated TAM | 119 | 0.423913 | 0.336957 | 0.239130 |
| 17 | 0 | No canonical TAM | 5 | — | — | — |
| 18 | 181 | C1QC-associated TAM | 257 | 0.563536 | 0.381215 | 0.055249 |
| 19 | 214 | C1QC-associated TAM | 271 | 0.546729 | 0.378505 | 0.074766 |
| 20 | 206 | C1QC-associated TAM | 255 | 0.635922 | 0.266990 | 0.097087 |
| 21 | 168 | C1QC-associated TAM | 194 | 0.630952 | 0.255952 | 0.113095 |
| 22 | 0 | No canonical TAM | 6 | — | — | — |
| 23 | 593 | C1QC-associated TAM | 804 | 0.615514 | 0.352445 | 0.032040 |
| 24 | 559 | C1QC-associated TAM | 750 | 0.626118 | 0.338104 | 0.035778 |
| 25 | 0 | No canonical TAM | 29 | — | — | — |

-> canonical TAM이 거의 관찰되지 않거나 Macrophage/myeloid cell 수가 너무 적은 sample은 제외하겠다. 자세한 제외 기준은 해당 노트북 3번 참조.

- 전체 샘플: 26개
- 제외 샘플: [4, 5, 6, 9, 13, 17, 22, 25]
- 유효 샘플: 18개

**Sprearman correlation analysis**

Sample 별 TAM subtype proportion과 broad immune cell type proportion 사이의 monotonic relationship을 탐색하기 위해 Spearman correlation을 계산하였다.  
단 sample 수가 제한적이므로 p-value는 확정적 통계 검정보다는 탐색적 지표로 해석하였다. 또한 TAM subtype proportion과 Mono/Macro/DC 또는 Mixed myeloid proportion은 서로 독립적인 변수라기보다 부분적으로 같은 myeloid compartment에서 유래하므로, 해당 상관은 compositional dependency를 고려하여 해석하였다.

| TAM feature | B prop | Mixed T/neutrophil prop | Mixed myeloid prop | Mono/Macro/DC prop | NK prop | Neutrophil prop | T prop |
|---|---:|---:|---:|---:|---:|---:|---:|
| C1QC/SPP1 mixed prop | 0.1864 | 0.2645 | 0.3968 | 0.0850 | 0.0123 | 0.7632 | 0.7632 |
| C1QC TAM prop | 0.0577 | 0.1279 | 0.1626 | 0.3900 | 0.5758 | 0.8740 | 0.7293 |
| FCN1 inflammatory myeloid prop | 0.8230 | 0.0913 | 0.6627 | 0.8676 | 0.0016 | 0.5590 | 0.5100 |
| ISG15 TAM prop | 0.9870 | 0.0110 | 0.0148 | 0.1288 | 0.0002 | 0.0009 | 0.0102 |
| SPP1 TAM prop | 0.4941 | 0.8167 | 0.0083 | 0.0590 | 0.5534 | 0.1600 | 0.1736 |

Broad feature과 TAM feature을 비교하여 p-value를 낸 표이다.  

- FDR 보정(Benjamini-Hochberg) 걸어서 35개 중 진짜 살아남는 것 추려야할듯
- 0.05 넘는 것도 버리지 말고 "trend"로 남기기 특히 r 큰 것들 -> 표본 늘리면 유의해질 candidate
**이거 진행하고 readme 다시 작성해야할듯**

---

# Methodology

```
[Phase1] GEO 공개 데이터 다운로드 (폐암 tumor-infiltrating immune cells)
       ↓
QC → Normalization → HVG 선택 → PCA → Harmony → UMAP → Leiden
       ↓
Broad cell-type annotation (Figure 1E marker 기반) → MoMøDC candidate 추출
       ↓
Figure 5B reference score 기반 MoMøDC 재정제 (Mono_like / Mac_like / MonoDC_like)
       ↓
[Phase 2a-1] Mac_like subset 재클러스터링 + TAM subtype 초기 annotation (gene-set score)
       ↓
[Phase 2a-2] DEG 분석(Wilcoxon, vs-rest) → Supplementary Table S3 signature validation → 최종 annotation 확정 (DEG-A)
       ↓
Canonical TAM state 간 직접 비교 (DEG-B)
       ↓
[Phase 2a-3] TME 세포 구성 분석 (샘플별 TAM 비율 / 전체 TME broad celltype 비율)
       ↓
[Phase 2b] 다암종 확장 (GSE154763, 8개 암종) — annotation 기반 + marker score 기반 검증
       ↓
[Phase 2c] Sample-level immune ecosystem 상관 분석 (Spearman correlation → permutation test → BH-FDR)
       ↓
[Phase 2c] sample-level immune ecosystem analysis
       ↓
sample별 TAM-associated state composition 계산
       ↓
sample별 T cell / Treg / DC / NK 등 immune composition 계산
       ↓
TAM state composition × immune ecosystem association 분석
       ↓
robustness / permutation-based exploratory evaluation
       ↓
[Phase 3] spatial transcriptomics 기반 TAM niche analysis
       ↓
spatial dataset 선정 및 QC
       ↓
scRNA-seq reference 기반 cell-type mapping 또는 signature scoring
       ↓
C1QC-associated / SPP1-associated TAM program의 spatial distribution 추정
       ↓
주변 세포 조성 및 spatial neighborhood 비교
       ↓
spatial niche 및 local cellular context 해석
```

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

# Data
이 프로젝트는 GEO 공개 데이터를 사용합니다.

| 소스 | 데이터셋 | 내용 | Phase |
|------|----------|------|-------|
| GEO (NCBI) | GSE127465 | 폐암 tumor-infiltrating immune cells scRNA-seq | Phase 1~2a, 2c |
| GEO (NCBI) | GSE154763 | 8개 암종 골수계 세포 pan-cancer atlas (Set 1) | Phase 2b |
| GEO (NCBI) | GSE131907 | 폐선암 LUAD (~208k cells) | Phase 2b (optional) |
| GEO (NCBI) | GSE122960 | 정상 폐 (Healthy lung) | Phase 2b (optional) |
| ArrayExpress (EBI) | E-MTAB-13530 | NSCLC spatial transcriptomics (10x Visium, 40 sections: tumor 20 / adjacent 16 / healthy 4), H&E 포함 | Phase 3 |
| ArrayExpress (EBI) | E-MTAB-13526 | NSCLC scRNA-seq (De Zuani et al. 2024, spatial과 matched) | Phase 3 (optional) |

**Phase 3 데이터 선정 기준**  
- tumor tissue spatial transcriptomics expression matrix 및 spatial coordinate 제공
- macrophage/TAM-associated signal을 평가할 수 있는 coverage
- 가능한 경우 multiple patient 또는 section 포함
- 가능하면 lung cancer 우선, 데이터 적합성이 낮으면 다른 solid tumor로 확장
- matched scRNA-seq 또는 reference annotation 제공 시 우선순위 상승
- H&E image 및 clinical metadata는 선택 조건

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

# Pipeline Design (Phase 3 예정)

Phase 3에서는 분석 파이프라인을 `src/` 모듈로 분리하여 데이터셋 교체 시 파라미터 설정만으로 재실행 가능하도록 설계할 예정이다.
현재는 `utils/` 패키지로 경로 관리 및 validation helper를 모듈화하였다.

---

# Tech Stack

- Python - Scanpy, Harmony, pandas, matplotlib, seaborn, upsetplot
- Spatial analysis 예정 - Squidpy, cell2location 또는 RCTD
- Jupyter Notebook

---

# Environment

```bash
conda env create -f environment.yml
conda activate spatial
```

패키지 상세 내역: [docs/environment.md](docs/environment.md)

 본 분석은 Windows 환경에서 재현성을 확인하였다.  
PCA, UMAP, Leiden 단계에는 'random_state = 42'를 지정했으나, OS 및 패키지 버전 차이에 따라 결과가 일부 달라질 수 있다.  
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

---
# References

## Primary literature

**Phase 1 — reference scRNA-seq (GSE127465)**
Zilionis R, Engblom C, Pfirschke C, et al. *Single-cell transcriptomics of human and mouse lung cancers reveals conserved myeloid populations across individuals and species.* Immunity. 2019;50(5):1317–1334.
- Phase 1 broad annotation: Figure 1E lineage marker (CD19/CD3E/NCR1/CSF1R/CSF3R/LILRA4)
- Phase 1 MoMøDC 재정제: Figure 5B reference state score (hMac1–9, hMonoDC, hMono1–3)
- Phase 3 비면역 라벨 복원: 저자 cell metadata의 Major cell type
  (docs/refer/ 내 supplementary 자료 참조)

**Phase 2 — TAM subtype 정의 앵커**
Nguyen TDT, Lee AJ, Park HJ, et al. *Pan-Cancer Single-Cell RNA Sequencing Analysis Refines Multi-Origin Monocyte and Macrophage Lineages.* Cancer Immunol Res. 2026;14:350–366.
- Supplementary Table S3 (DEGs of myeloid subtypes): C1QC / SPP1 / ISG15
  TAM subtype marker set

**Phase 3 — spatial 원논문 (E-MTAB-13530 / E-MTAB-13526)**
De Zuani M, et al. *Single-cell and spatial transcriptomics analysis of non-small cell lung cancer.* Nat Commun. 2024. (PMC11116453)
- Visium spot QC (total UMI > 800), q05 abundance, cell2location deconvolution 프로토콜 참조
- 본 프로젝트는 De Zuani의 자체 reference/명명축과 독립적으로, Nguyen(면역) + Zilionis(비면역) 기반 reference를 적용하여 동일 공간 생물학에 수렴하는지 검증

## Methods & tools
- Wolf FA, et al. *SCANPY: large-scale single-cell gene expression data analysis.* Genome Biol. 2018.
- Korsunsky I, et al. *Fast, sensitive and accurate integration of single-cell data with Harmony.* Nat Methods. 2019.
- Kleshchevnikov V, et al. *Cell2location maps fine-grained cell types in spatial transcriptomics.* Nat Biotechnol. 2022. (Phase 3 예정)
- Palla G, et al. *Squidpy: a scalable framework for spatial omics analysis.* Nat Methods. 2022. (Phase 3 예정)

---

# Notes
- 바이오 용어 단어장: See [docs/bioinformatics_concepts.md](docs/bioinformatics_concepts.md)
