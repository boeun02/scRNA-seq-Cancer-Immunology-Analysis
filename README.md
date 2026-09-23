# scRNA-seq Cancer Immunology Analysis

Single-cell RNA sequencing pipeline for reproducible macrophage-associated immune state characterization in lung cancer tumor microenvironment

---

## Project Motivation

컴퓨터공학을 전공했지만, 이전부터 생명과학 분야에 관심을 가지고 있었다. 다만 생명과학에 대한 지식은 고등학교에서 배운 내용에 머물러 있었고, 비전공자인 내가 가진 기술을 이 분야에 어떻게 연결할 수 있을지는 명확하지 않았다.

생명과학과 관련된 사이드 프로젝트를 탐색하던 중 single-cell RNA sequencing(scRNA-seq)을 접했다. 하나의 조직을 구성하는 세포들을 개별적인 전사체 수준에서 분석할 수 있다는 점과, 실험으로 생산된 생물학적 데이터를 프로그래밍과 통계적 방법으로 해석한다는 점이 흥미로웠다. 특히 scRNA-seq은 기존의 컴퓨터공학 및 데이터 처리 경험을 생물학적 질문에 연결할 수 있는 구체적인 접점으로 보였기에 더 끌렸던 것 같다.

이후 Python 기반 단일세포 분석 라이브러리인 Scanpy와 공개 데이터 저장소인 GEO를 이용해 폐암 scRNA-seq 데이터의 전처리와 세포 군집화를 재현하기 시작했다. 처음에는 데이터의 구조와 기본적인 분석 흐름을 이해하는 것이 목표였지만 원자료와 선행연구의 분석 과정을 추적하는 동안 종양연관대식세포(tumor-associated macrophages, TAMs)의 이질성을 다룬 연구를 접했다. 동일한 대식세포 계열 안에서도 C1QC, SPP1, ISG15 등의 서로 다른 전사 프로그램이 관찰된다는 점에 흥미를 느끼고 본격적으로 확장이 시작되었다.

초기의 질문은 “공개된 폐암 데이터에서도 이러한 TAM 상태가 재현되는가?”였지만 분석을 진행하면서 세 상태는 실제로 얼마나 구분되는지, 고정된 subtype이 아니라 중첩되거나 전환될 수 있는 transcriptional state는 아닌지, 각 상태가 어떤 기능적 특성과 주변 세포 관계를 나타내는지에 대한 질문으로 확장되었다. 더 나아가 이러한 관계가 여러 암종에서 재현되는지, 실제 조직 내에서 특정한 공간적 niche로 나타나는지까지 확인하고자 했다.

이에 따라 본 프로젝트는 scRNA-seq 분석 방법을 익히기 위한 재현 분석에서 출발하여, TAM의 전사적 이질성과 종양미세환경 내 관계를 단계적으로 검증하는 연구형 프로젝트로 발전했다. 이 과정은 컴퓨터공학적 분석 역량을 생물학적 질문에 적용해 본 첫 시도이자, 계산생물학을 새로운 연구 방향으로 구체화한 출발점이 되었다.

---

## Introduction

종양미세환경(tumor microenvironment, TME)은 종양세포뿐 아니라 면역세포, 섬유아세포, 혈관 및 세포외기질로 구성된 복합적인 생태계이다. 이들 구성요소 간의 상호작용은 종양의 성장과 침윤, 면역회피 및 치료 반응에 영향을 미친다. 특히 종양연관대식세포(tumor-associated macrophages, TAMs)는 식세포 작용과 염증 조절뿐 아니라 면역억제, 혈관신생, 조직 재구성 등 다양한 기능을 수행하며 종양 진행에 관여한다.

TAM은 전통적으로 염증성 M1과 면역억제성 M2 표현형으로 구분되어 왔다. 그러나 실제 종양조직의 대식세포는 두 범주 중 하나로 명확하게 구분되기보다, 조직 기원과 미세환경 신호에 따라 여러 기능적 프로그램이 중첩된 이질적인 상태를 나타낸다. 따라서 M1/M2 이분법만으로는 생체 내 TAM의 복잡성을 충분히 설명하기 어렵다.

단일세포 RNA 시퀀싱은 이러한 대식세포 이질성을 세포 단위에서 분석할 수 있게 하였다. NSCLC의 종양침윤 골수계 세포를 분석한 연구에서는 환자와 종을 넘어 보존되는 다양한 myeloid cell state가 보고되었으며, 단순한 M1/M2 분류보다 복잡한 TAM 구성이 제시되었다. 또한 15개 암종, 210명의 환자를 통합한 pan-cancer 분석에서는 C1QC, SPP1, interferon-response 유전자 등으로 특징지어지는 대식세포 집단이 확인되었고, 그 구성과 전사적 특성이 암종 및 조직 환경에 따라 달라질 수 있음이 보고되었다.

보통 C1QC-associated TAM은 C1QA, C1QB, C1QC, APOE 및 지질대사·식세포 관련 유전자 발현으로, SPP1-associated TAM은 SPP1과 extracellular matrix remodeling, angiogenesis 및 hypoxia 관련 프로그램으로 주로 특징지어진다. ISG15-associated TAM은 ISG15, IFIT1, RSAD2, CXCL10 등 interferon-stimulated gene의 발현을 나타낸다. 그러나 이러한 명칭은 완전히 고정되고 상호배타적인 세포 유형이라기보다, 특정 전사 프로그램이 우세한 대식세포 상태를 가리킬 가능성이 있다. 따라서 개별 marker의 발현만으로 subtype을 정의하기보다 다중 유전자 signature, cluster-level expression pattern 및 차등발현 특성을 함께 검토해야 한다.

본 프로젝트에서는 공개된 NSCLC scRNA-seq 데이터를 이용해 종양 면역미세환경을 재구성하고, 단핵구–대식세포 계열에서 C1QC-, SPP1- 및 ISG15-associated transcriptional state가 재현되는지를 평가한다. Phase 1에서는 원 연구의 전처리 과정과 주요 면역세포 구성을 재현하여 분석 기반을 구축한다. Phase 2에서는 단핵구–대식세포 계열을 재클러스터링하고, marker module과 차등발현 분석을 통해 각 TAM 상태의 분리도와 전사적 특성을 검토한다. 이후 Phase에서는 Phase 2에서 정립한 signature를 기반으로 암종 간 보존성과 종양조직 내 공간적 niche를 검증하고자 한다.

---

## Research Question
> **Phase 1** — Reconstruction of the NSCLC immune landscape
공개 scRNA-seq 데이터인 GSE127465를 직접 전처리하여 폐암의 tumor-infiltrating immune cell landscape를 재구성하고, 주요 면역세포 집단을 전사적 근거에 따라 annotation할 수 있는가?
>

> **Phase 2** — Transcriptional characterization and cross-cancer validation of TAM states
폐암 종양미세환경에서 C1QC-, SPP1- 및 ISG15-associated macrophage state는 전사적으로 구별되는가? 이러한 상태는 pan-cancer 코호트에서도 재현되며, 암종에 따라 어떤 분포 차이를 보이는가?  
>
> 또한 초기 annotation이 불확실한 세포 집단을 marker expression과 차등발현 분석을 통해 어떻게 재평가할 수 있는가? 환자별 TAM state 구성의 차이는 전체 종양면역 생태계의 차이와 연관되는가?
>
 
> **Phase 3** — Spatial validation of TAM-associated niches
scRNA-seq에서 정의한 C1QC- 및 SPP1-associated TAM program은 실제 종양조직에서 서로 다른 spatial niche와 local cellular context를 형성하는가?

> **Phase 4** — Complement–interferon crosstalk within TAM programs (in progress)
(foundation) Phase 2에서 정의한 C1QC- 및 ISG15/SPP1-associated program이 한 세포에서 함께 나타나는 mixed(이중양성) 집단은 실제 전이적(intermediate) TAM 상태인가, 아니면 doublet·ambient RNA·군집 해상도에서 비롯된 아티팩트인가?
>
(main) C1q(보체)-associated program과 ISG15/IFN(인터페론)-associated program은 TAM 내에서 상호배타적으로 나타나는가, 공활성인가? 즉 C1q program이 TAM 인터페론 program의 억제자(brake)로 작동한다는 가설이 module-level 상관 및 공간 배치에서 지지되는가?
>
(spatial) 두 program은 종양조직에서 서로 다른 spatial niche를 형성하는가? — Phase 3의 공간 분석을 IFN program까지 확장하여 검증.
>

---

## Key Findings

**1. TAM state의 전사적 구별**  
C1QC-, SPP1- 및 ISG15-associated TAM population을 subtype-versus-rest와 subtype 간 pairwise DEG 분석으로 비교하였다. 각 population에서 canonical signature의 유지 여부를 두 분석 방향에서 검토함으로써 annotation의 전사적 근거를 평가
하였다.

**2. Pan-cancer 재현성과 암종별 이질성**  
총 8개 암종에서 TAM-associated transcriptional state의 재현성을 평가하였다. C1QC-associated program은 여러 암종에서 비교적 일관되게 관찰된 반면, SPP1- 및 ISG15-associated program의 분포는 암종에 따라 더 큰 차이를 보였다.

**3. ISG15-associated TAM과 면역 생태계의 연관성**  
Sample-level 분석에서 ISG15-associated TAM 비율은 lymphoid/NK compartment와 양의 상관을 보였다. 특히 T-cell proportion과 강한 상관관계가 관찰되었으며(r = 0.84, FDR-adjusted p < 0.05), C1QC- 및 SPP1-associated TAM에서는 다중검정 보정 후 유의한 연관이 확인되지 않았다. 이는 ISG15-associated TAM이 interferon-rich lymphoid immune context와 선택적으로 연관될 가능성을 시사한다.

**4. Spatial niche 검증 진행 중**  
Phase 2에서 확인한 TAM–immune ecosystem association이 실제 조직 내 공간적 공존 관계로 이어지는지 spatial transcriptomics 데이터를 이용해 검증하고 있다.

---

## Study Design

본 프로젝트는 공개 NSCLC scRNA-seq 데이터의 재현 분석에서 출발하여, TAM-associated transcriptional state의 분류, pan-cancer 재현성, sample-level immune ecosystem 및 spatial niche를 순차적으로 분석한다.

**Phase 0**: scanpy tutorial 설명  
**Phase 1**: NSCLC scRNA-seq 전처리 및 주요 면역세포 landscape 재구성  
**Phase 2A**: 단핵구–대식세포 재분석 및 C1QC/SPP1/ISG15-associated state 평가  
**Phase 2B**: DEG 및 pan-cancer 분석을 통한 전사적 특성과 재현성 검증  
**Phase 2C**: Sample-level cell composition을 이용한 TAM–immune ecosystem 연관 분석  
**Phase 3**: Spatial transcriptomics 기반 TAM spatial niche를 순차적으로 분석하고 TAM 내 보체–인터페론 program의 상호작용을 검증한다.
**Phase 4**: TAM 내 complement(C1q)–interferon(ISG15/IFN) program 상호작용 분석 (진행중)

---

# Phase 1: GEO 데이터 전처리 및 Cell-Type Annotation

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

### Pipeline Correction Note
Phase 2 분석 중 `adata.raw`가 HVG selection 이후 시점에 백업되어, DEG 분석에 사용된 expression matrix의 gene coverage가 의도치 않게 축소된 상태였음을 확인하였다.
이를 수정하여 log-normalization 단계의 전체 gene(41,861개)을 보존한 matrix(`use_raw=True`) 기준으로 DEG 분석을 재실행하였으며, 본 README의 수치는 수정 후 결과를 반영한다.
수정 전후 결과 비교는 [phase1_scrna/03_troubleshooting_log.ipynb](phase1_scrna/03_troubleshooting_log.ipynb), [phase2_analysis/06_troubleshooting_log.ipynb](phase2_analysis/06_troubleshooting_log.ipynb)에 기록되어 있다.

---

## 초기 TAM subtype calling (Phase 2a-1)

Phase 1에서 정제된 `Mac_like` 세포(4,965 cells)만을 대상으로 HVG/PCA/Harmony/neighbors/UMAP/Leiden을 다시 수행하였다. 전체 데이터 임베딩에서는 TAM subtype 신호가 major lineage 분산에 묻히기 때문이다.  
Leiden resolution은 0.1~0.7 구간에서 silhouette score를 기준으로 비교하였으며(0.1이 가장 높지만 2개 cluster로 과도하게 coarse), fragmentation과의 균형을 고려하여 **resolution 0.4(8개 cluster)** 를 최종 선택하였다.

데이터의 원논문 Supplementary Table S3 marker set 기반 gene-set score(C1QC_associated, Resting C1QC, Activated C1QC, SPP1_associated, ISG15/interferon)를 계산하고, score 절대값이 아닌 **cluster 간 rank 비교**로 각 cluster를 subtype에 매핑하였다.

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

## Sample-level TAM composition & TME 구성 분석 (Phase 2a-3)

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

## Pan-cancer TAM subtype validation (Phase 2b — GSE154763, 8개 암종)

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

## 다암종 확장을 넘어: Sample-level Immune Ecosystem 상관 분석 (Phase 2c — GSE127465)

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

---

# Methodology

```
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

Phase 3 — Spatial niche 분석 (E-MTAB-13530, NSCLC Visium)
  Visium QC(UMI>800) → 20 sections 병합
  → tumor-only reference 구축 (Zilionis 비면역 + Nguyen TAM 3종, 28,560 cells / 17 types)
  → cell2location NB regression signature 학습 + spot별 q05 abundance 추정
  → C1QC/SPP1/ISG15 TAM spatial distribution 시각화
  → TAM간 co-localization 분석 (Spearman)
  → NMF niche factor 정의 → spatial niche 해석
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

# Tech Stack

- Python - Scanpy, Harmony, pandas, matplotlib, seaborn, upsetplot
- Spatial analysis 예정 - Squidpy, cell2location 또는 RCTD
- Jupyter Notebook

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

**Phase 3 — spatial 원논문 (E-MTAB-13530 / E-MTAB-13526)**
De Zuani M, et al. *Single-cell and spatial transcriptomics analysis of non-small cell lung cancer.* Nat Commun. 2024. (PMC11116453)
- Visium spot QC (total UMI > 800), q05 abundance, cell2location deconvolution 프로토콜 참조
- 본 프로젝트는 De Zuani의 자체 reference/명명축과 독립적으로, Nguyen(면역) + Zilionis(비면역) 기반 reference를 적용하여 동일 공간 생물학에 수렴하는지 검증

**Phase 4 — complement–interferon crosstalk within TAM programs (literature-grounded hypothesis)**

Sun L, Kees T, Roghanian A, et al. An SPP1-SOCS1 pathway constrains interferon responses in tumor-associated macrophages and shapes an immunosuppressive tumor microenvironment. Immunity. 2026;59(5):1422–1437.e9.
- (main 가설 템플릿) TAM 내 program이 인터페론 반응의 억제자로 작동하는 회로의 선례 — 본 프로젝트의 "C1q가 IFN program의 brake인가" 가설을 SPP1 축과 병렬로 프레이밍하는 근거
Lood C, Gullstrand B, Truedsson L, et al. C1q inhibits immune complex–induced interferon-α production in plasmacytoid dendritic cells: a novel link between C1q deficiency and systemic lupus erythematosus pathogenesis. Arthritis Rheum. 2009;60(10):3081–3090.
- (main 가설 씨앗) C1q가 다른 세포(pDC)에서 IFN 생산을 억제한다는 방향성 있는 선행 근거 — TAM에서 C1q–IFN 상호배타성을 예측하는 출발점
Wang Q, Yu Y, Ruan L, et al. Integrated single-cell and bulk transcriptomic analysis identifies a novel macrophage subtype associated with poor prognosis in breast cancer. Cancer Cell Int. 2025;25:119.
- (foundation) SPP1·C1QA 이중양성 TAM 집단을 독립적으로 보고한 사례 — 본 프로젝트 mixed 집단의 실재성 검증 및 doublet/continuum 판별의 비교 기준

## Methods & tools
- Wolf FA, et al. *SCANPY: large-scale single-cell gene expression data analysis.* Genome Biol. 2018.
- Korsunsky I, et al. *Fast, sensitive and accurate integration of single-cell data with Harmony.* Nat Methods. 2019.
- Kleshchevnikov V, et al. *Cell2location maps fine-grained cell types in spatial transcriptomics.* Nat Biotechnol. 2022.
- Palla G, et al. *Squidpy: a scalable framework for spatial omics analysis.* Nat Methods. 2022.

## Supporting / Interpretive references
- Chu X, Zhang Y, Cheng S. Heterogeneity of tumor-infiltrating myeloid cells in era of single-cell genomics. Chin J Cancer Res. 2022;34(6):543–553.
- Cheng S, Li Z, Gao R, et al. A pan-cancer single-cell transcriptional atlas of tumor infiltrating myeloid cells. Cell. 2021;184(3):792–809.
- Zheng X, Weigert A, Reu S, et al. Spatial Density and Distribution of Tumor-Associated Macrophages Predict Survival in Non-Small Cell Lung Carcinoma. Cancer Res. 2020;80(20):4414–4425.
  - NSCLC에서 TAM subtype의 공간적 밀도/분포가 생존율의 독립적 예측 인자
  - Phase 3 spatial niche 분석의 생물학적 동기

---

# Notes
- 바이오 용어 단어장: See [docs/bioinformatics_concepts.md](docs/bioinformatics_concepts.md)
