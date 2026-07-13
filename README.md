# scRNA-seq Cancer Immunology Analysis

Single-cell RNA sequencing pipeline for reproducible macrophage-associated immune state characterization in lung cancer tumor microenvironment

---

## Research Question
> **Phase 1**  
> GEO 공개 데이터(GSE127465)를 직접 전처리해서 폐암 tumor-infiltrating immune cell을 UMAP으로 시각화하고 세포 타입을 annotation할 수 있는가?

> **Phase 2a, b**  
> "폐암 TME에서 C1QC-associated, SPP1-associated 및 ISG15-associated TAM program은 단일 코호트에서 어떤 transcriptional state로 관찰되는가? 또한 별도 pan-cancer 공개 데이터에서 이와 관련된 macrophage distribution은 암종별로 어떻게 나타나는가?"
> 

> **Phase 2c**  
> “TAM-associated state composition의 차이는 sample level immune ecosystem과 어떤 관계를 보이는가?”
> 

> **Phase 3**  
> “scRNA-seq에서 정의한 C1QC-associated 및 SPP1-associated TAM program은 종양 조직 내에서 서로 다른 spatial niche 및 local cellular context와 연관되는가?”
> 

---

## Background
- Single-cell RNA sequencing(scRNA-seq)은 개별 세포 수준에서 유전자 발현을 측정한다.  
- Tumor Microenvironment(TME)는 암세포와 면역세포, 기질세포가 공존하는 복잡한 생태계로, 면역치료 반응의 핵심 결정 인자로 주목받고 있다.  
- 기존 연구는 bulk RNA-seq 중심이었으나, scRNA-seq을 통해 세포 타입별 이질성(heterogeneity)을 분해하면 치료 반응 예측에 새로운 관점을 제공할 수 있다.  
- 본 프로젝트는 TAM-associated transcriptional state를 세포 단위에서 탐색한 뒤 sample-level immune ecosystem 및 spatial niche와의 연결을 단계적으로 분석하는 것을 목표로 한다.


---

# Phase 2: Macrophage-Associated Immune State Analysis

본 분석은 Nguyen et al. (Cancer Immunol Res, 2026)에서 보고된 pan-cancer macrophage lineage 분류 체계를 참조하여,  
GSE127465 폐암 데이터에서 C1QC-, SPP1-, ISG15-associated TAM program의 전사적 특징을 탐색하고 별도 pan-cancer 데이터에서 관련 macrophage state distribution을 비교하였다.

> Reference: Nguyen TDT et al., Cancer Immunol Res 2026;14:350–66  
> Corresponding authors: Inkyung Jung (KAIST), Woong-Yang Park

### Pipeline Correction Note
Phase 2 분석 중 `adata.raw`가 HVG selection 이후 시점에 백업되어, DEG 분석에 사용된 expression matrix의 gene coverage가 의도치 않게 축소된 상태였음을 확인하였다.
이를 수정하여 log-normalization 단계의 전체 gene을 보존한 matrix 기준으로 DEG 분석을 재실행하였으며, 본 README의 수치는 수정 후 결과를 반영한다.
수정 전후 결과 비교는 phase2 troubleshooting log issue 6에 기록되어 있다.


---

## 데이터 분석 결과 (Phase 1a — Broad immune clustering/annotation GSE127465 폐암)

 GSE127465 폐암 데이터의 원 논문을 기반으로 Figure E를 참고하여 Broad immune population marker를 확인하여 clustering을 진행했다.
 
 GSE127465 폐암 데이터 중 26개의 human sample TSV 파일을 AnnData로 병합한 후,
 QC -> Normalization -> HVG -> PCA -> BatchCorrection -> Clustering -> Annotation 순서로 진행한다.

Clustering 단계에서는 immune markers를 원 논문 Figure E를 기반으로 작성하였다.
- CD19: B cell
- CD3E: T cell
- NCR1: NK cell
- CSF1R: Mono / Macro / DC
- CSF3R: Neutrophil
- LILRA4: pDC

Broad annotation은 Leiden resolution 0.5에서의 coarse cluster를 기준으로 수행하였다. 일부 cluster는 서로 다른 lineage marker signal을 함께 보여 single lineage로 강제 분류하지 않았다. 특히 cluster 3은 CSF1R 중심의 myeloid signal과 일부 CSF3R/LILRA4 signal을 포함하여 Mixed myeloid로, cluster 5는 CD3E와 CSF3R signal을 함께 보여 Mixed T/neutrophil-like로 annotation하였다.

결과로 나온 annotation 이름과 세포 count 수는 다음과 같다.

- T cell: 10773
- Mixed T/neutrophil-like: 4060
- B cell: 4591
- NK cell: 2143
- Mono/Macro/DC: 4803
- Mixed myeloid: 4766
- Neutrophil-like: 7159
- Unresolved: 6565

Phase 1a에서는 QC / normalization / HVG / PCA / Harmony / UMAP / Leiden 완료 상태로 중간 저장하고, macrophage identity는 Phase 1b에서 정제한다.

 
 ---
 
 ## 데이터 분석 결과 (Phase a2 — Macrophage refinement clustering/annotation GSE127465 폐암)
 
 Figure 5B reference profile을 이용해 MoMøDC candidate population을 정제하고 hMac-like population만 선별하여 Phase 2 TAM subtype analysis의 입력 데이터로 저장한다.

 엑셀 시트를 불러와서 각 state에서 다른 state보다 높은 gene을 extrct한다. 이때 hMac1~9를 유지하고 처음부터 전부 합쳐서 macrophage marker로 만들지 않는다.

 이후 Phase 2에서 C1QC/SPP1/ISG15 TAM state를 독립적으로 평가하기 위해 broad macrophage refinement signature에서는 핵심 TAM anchor gene을 제외하고 reference score를 전체 cell에 계산한다.

 Figure 5B에서 정의된 human myeloid state signature를 이용하여 각 세포의 monocyte, macrophage 및 monocyte-derived dendritic cell 계열 유사도를 계산한다. 각 계열 내부에는 여러 세부 state가 존재하므로, 세포별로 해당 계열에서 가장 높은 signature score를 대표 점수로 사용하였다.

UMAP 분포와 cluster별 reference score를 함께 확인한 결과, Leiden cluster 1, 2, 3, 13을 Mo/Mφ/DC 계열 후보로 선정하였다.

- Cluster 1: hMono score가 가장 높아 monocyte-like population으로 판단
- Cluster 2: hMac score가 가장 높아 macrophage-like population으로 판단
- Cluster 3: hMono score가 높아 monocyte-like population으로 판단
- Cluster 13: hMono score가 높아 monocyte-like population으로 판단

현재 데이터에서는 뚜렷하게 높은 hMonoDC score를 보이는 cluster가 확인되지 않았으므로, 선정된 cluster는 주로 hMono 및 hMac reference score에 의해 결정되었다.

다만 monocyte와 macrophage는 연속적인 분화 상태를 형성할 수 있으며, signature score만으로 최종 세포 정체성을 확정할 수 없다. 따라서 이 단계에서는 후보 cluster를 넓게 추출하고, 이후 canonical marker expression, cluster marker, DEG 및 필요할 경우 세부 state score를 이용하여 macrophage population을 추가로 선별한다.

is_momdc_candidate에서 True로 체크한 클러스터들만 선택하여 subset을 생성하고 subset 전용 HVG/PCA를 진행하여
- fig5b_hMono_max_score
- fig5b_hMonoDC_score
- fig5b_hMacCyc_score
를 도출해낸다.

leigden group과 비교하여 Mono_like, Mac_like,MonoDC_like, unresolved 네가지로 나눠 2차로 clustering을 진행한다.
여기에서 진짜 Macrophage Cluster가 도출된다.

---


## 재현 결과 (Phase 2a-1 — GSE127465 폐암)

 논문 Figure 2E와 Figure S3에 제시된 TAM subtype marker expression pattern을 기반으로 C1QC+ TAM, SPP1+ TAM, ISG15+ TAM(candidate) 및 C1QC/SPP1 Mixed candidate subtype annotation을 수행하였다.
 Table 1의 major marker gene 대신 figure s3에 제시 된 상위 marker gene을 사용했다. -> 참고한 논문과 사용한 데이터가 다르기 때문에

 Dotplot, gene score, UMAP distribution을 종합적으로 검토한 결과, GSE127465에서도 논문에서 제시된 C1QC-associated 및 SPP1-associated transcriptional program과 유사한 macrophage population이 관찰되었다. 
Marker expression이 약하거나 core subtype과 UMAP상 인접하지만 독립 cluster로 분리된 ISG15+ TAM은 candidate로 분리하였고 이후 DEG signature overlap을 통해 대표 subtype으로 통합할지 여부를 검토하였다.  
외에도 특정 cluster는 C1QC-associated와 SPP1-associated score가 모두 양수로나타나 score만으로는 subtype을 단정하지 않고 Table S3 marker dotplot과 cluster-specific DEG를 함께 확인하여 최종 분류한다.
Subtype annotation의 검증에는 논문 Supplementary Table S3에 보고된 TAM subtype별 DEG signature를 사용하였다.    

> Annotation reference
> * Figure 2E: subtype marker expression pattern
> * Figure S3: subtype functional characteristics 및 marker distribution
 
> Validation reference
> * Supplementary Table S3: TAM subtype-specific DEG signatures

---
## 재현 결과 (Phase 2a-2 — GSE127465 폐암)

### TAM subtype validation (DEG-A)

DEG-A 단계에서는 Dotplot, gene score, UMAP distribution 및 DEG signature overlap을 함께 사용하여 TAM subtype annotation을 검토한다.
본 분석은 위에서 말한 기반으로 수행한 annotation이 cluster-level DEG에서도 일관된 전사적 program으로 나타나는지 확인하기 위한 내부 검증 단계이다.  

Candidate subtype을 대표 subtype으로 승격시키기 전에, 각 cluster의 top 50 DEG와 논문 Supplementary Table S3의 TAM subtype-specific DEG signature 간 overlap을 계산하였다.  

| # | My subtype | Paper signature | Paper signature size | My top N | Overlap count | Overlap ratio | Overlap genes | Overlap ranks |
|---:|---|---|---:|---:|---:|---:|---|---|
| 0 | C1QC-associated TAM | Activated C1QC+ TAMs | 25 | 50 | 14 | 0.56 | SELENOP, PLTP, FOLR2, APOE, SLC40A1, C1QA, LGM... | 1, 3, 4, 7, 9, 10, 11, 12, 13, 18, 29, 42, 47, 49 |
| 1 | C1QC/SPP1 mixed-program TAM candidate | SPP1+ TAMs | 25 | 50 | 3 | 0.12 | MARCO, FN1, INHBA | 10, 25, 36 |
| 2 | FCN1+ monocyte-like / inflammatory myeloid population | Resting C1QC+ TAMs | 25 | 50 | 0 | 0.00 | — | — |
| 3 | ISG15-associated TAM | ISG15+ TAMs | 25 | 50 | 15 | 0.60 | CXCL10, CXCL11, CXCL9, GBP1, IDO1, GBP5, GBP4, ... | 1, 2, 3, 4, 7, 9, 10, 12, 16, 18, 19, 20, 36, ... |
| 4 | SPP1-associated TAM | SPP1+ TAMs | 25 | 50 | 8 | 0.32 | SPP1, CLEC5A, RGCC, FBP1, FABP5, CSTB, C15orf4... | 1, 4, 7, 9, 11, 16, 25, 46 |

Size-matched reference signature와 각 TAM state의 DEG top 50과 비교한 결과 C1QC-associated, SPP1-associated, ISG14-associated TAM program이 각각 대응하는 reference signature과 가장 높은 overlap을 보였다.

밑의 Dotplot은 Supplementary Table S3에서 정리한 subtype-specific DEG signature 중 대표 유전자를 선별하여 dotplot으로 시각화 했다.  
이를 통해 DEG overlap에서 확인 된 subtype 별 signature가 실제 expression pattern에서도 일관되게 나타나는지 검토하였다.   

<최신 데이터 기준으로 사진 변경하기 phase2a - 5. TAM subtype signature dotplot>
![Phase2a Dotplot](docs/figures/phase2a_tam_dotplot.png)  

**Interpretation**
GSE127465의 macrophage-like population은 macrophage만 있는 것이 아니라 서로 다른 transcriptional program을 가진 여러 myeloid state로 구성되어 있었다.
- C1QC-associated TAM: Activated C1QC+ TAM signature와 14/25의 overlap을 보였으며, complement-associated 및 tissue-resident/lipid-handling macrophage program을 나타냈다.
- SPP1-associated TAM: SPP1+ TAM signature와 8/25의 overlap을 보였고, SPP1, FABP5, CLEC5A, CD9 등을 포함한 SPP1-associated program을 보였다.
- ISG15-associated TAM: ISG15+ TAM signature와 15/25의 overlap을 보였으며, CXCL10, CXCL11, CXCL9, IDO1, GBP1, GBP4, GBP5 등을 포함한 IFN-associated transcriptional program을 강하게 재현하였다. 하여 Phase 1에서는 ISG15-associated candidate였으나 ISG15의 Main TAM으로 승격시켰다.
- C1QC/SPP1 mixed-program TAM candidate: 두 canonical TAM axis의 일부 feature를 공유하지만 어느 한 subtype의 signature가 충분히 우세하지 않아 mixed state로 유지하였다.
- Unresolved TAM-like: population은 FCN1, S100A12, S100A8, CX3CR1, SELL 중심의 monocyte-like DEG pattern과 reference TAM signature이 나타나지 않는것을 보아, excluded FCN1+ monocyte-like / inflammatory myeloid population으로 재해석하였다.

본 해석은 marker score, subtype-level DEG, Supplementary Table S3 signature overlap, dotplot 기반의 transcriptional annotation에 근거한다.

---

### 추가검증 — Canonical TAM state 간 direct comparison (DEG-B)

C1QC-associated TAM, SPP1-associated TAM, ISG15-associated TAM이 동일한 TAM subset 내에서 직접 비교했을 때도 서로 구별되는 transcriptional program을 보이는지 검증한다.  
분석 대상은 위 세개의 cannonical state로 제한하고 C1QC/SPP1 mixed-program TAM과 FCN1+ monocyte-like / inflammatory myeloid population은 canonical TAM state 간 차이를 명확히 보기 위해 제외하였다.

DEG-B는 canonical TAM state 간 직접 비교를 수행하여 각 subtype의 특징이 다른 TAM state가 포함된 비교에서도 유지되는지 확인한다.

세개의 canonical TAM state로 pairwise comparison를 수행하기에 총 3! 개수의 DEG 관찰 결과가 도출된다.

===== DEG-B expected signature overlap summary =====
| # | Comparison | Paper signature | Overlap count | Signature size | Overlap ratio in signature | Overlap ratio in top DEG | Matched genes |
|---:|---|---|---:|---:|---:|---:|---|
| 0 | C1QC-associated TAM > SPP1-associated TAM | Resting C1QC+ TAMs | 12 | 25 | 0.48 | 0.24 | APOE, C1QA, C1QB, C1QC, CD74, HLA-DPA1, HLA-DP... |
| 1 | SPP1-associated TAM > C1QC-associated TAM | SPP1+ TAMs | 8 | 25 | 0.32 | 0.16 | C15ORF48, CLEC5A, CSTB, FABP5, FBP1, INHBA, RG... |
| 2 | C1QC-associated TAM > ISG15-associated TAM | Activated C1QC+ TAMs | 9 | 25 | 0.36 | 0.18 | APOE, DAB2, FOLR2, LGMN, MRC1, MS4A4A, PLTP, S... |
| 3 | ISG15-associated TAM > C1QC-associated TAM | ISG15+ TAMs | 15 | 25 | 0.60 | 0.30 | ANKRD22, CD40, CXCL10, CXCL11, CXCL9, GBP1, GB... |
| 4 | SPP1-associated TAM > ISG15-associated TAM | SPP1+ TAMs | 11 | 25 | 0.44 | 0.22 | CD9, CSTB, CTSL, FABP5, FBP1, MARCO, PLIN2, RG... |
| 5 | ISG15-associated TAM > SPP1-associated TAM | ISG15+ TAMs | 10 | 25 | 0.40 | 0.20 | ANKRD22, CD40, CXCL10, CXCL11, CXCL9, GBP1, GB... |

<DEG-B top 50 signature heatmap 이미지 삽입>
<DEG-B top 50 signature bar-plot 이미지 삽입>

**Interpretation**
- C1QC-associated TAM: C1QC-associated reference signature와 일관된 overlap을 보였으며, DEG-B direct comparison에서도 C1QC-associated macrophage program을 유지하였다.
- SPP1-associated TAM: SPP1+ TAM reference signature와 일치하는 DEG pattern을 보였으며, C1QC-associated 및 ISG15-associated TAM과 직접 비교했을 때도 SPP1-associated program을 유지하였다.
- ISG15-associated TAM: ISG15+ TAM reference signature와 가장 강한 overlap을 보였으며, CXCL10, CXCL11, CXCL9, IDO1, GBP family 등을 포함한 IFN/chemokine-associated program을 나타냈다.
- C1QC/SPP1 mixed-program TAM candidate: C1QC-associated 및 SPP1-associated feature를 일부 함께 보였으나, 어느 한 canonical TAM state로 강제 분류하기에는 근거가 제한적이므로 mixed-program candidate로 유지하였다.
- FCN1+ monocyte-like / inflammatory myeloid population: FCN1, S100A8, S100A12, CX3CR1, SELL 등이 우세하고 canonical TAM reference signature와의 overlap이 제한적이었으므로, canonical TAM state 간 direct comparison에서는 제외하였다.

---

### Final annotation summary

| 최종 subtype | 특징 | 세포 수 |
|---|---|---|
| C1QC-associated TAM | C1QC-associated macrophage program | 2012 |
| SPP1-associated TAM | SPP1-associated program | 1358 |
| FCN1+ monocyte-like / inflammatory myeloid population | - | 1061 |
| C1QC/SPP1 mixed-program TAM candidate | C1QC와 SPP1 두 axis 혼재하지만 어느 한 subtype의 signature도 우세하지 않음 | 943 |
| ISG15-associated TAM | IFN-associated transcriptional program | 261 |
| Unresolved | monocyte-like DEG pattern과 reference TAM signature의 부재를 보여, excluded FCN1+ monocyte-like / inflammatory myeloid population으로 재해석 | 0 |


---

## Lung-cancer TME composition analysis (Phase 2a-3 — GSE127465 폐암)

TME 단계는 TAM subtype별 cell수/rate를 sample 단위로 계산하여 TME에서 C1QC+ TAM과 SPP1+ TAM, ISG15+ TAM의 구성 비율이 sample마다 어떻게 다른지 확인하는 것이다. 

DEG에서 gene-level analysis를 했다면 TME에서는 cell-level analysis를 진행한다.  

**TAM TME cell 구성 확인**
| Sample | C1QC-associated TAM | SPP1-associated TAM | ISG15-associated TAM | C1QC/SPP1 mixed-program TAM candidate | FCN1+ monocyte-like / inflammatory myeloid population | Unresolved |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 148 | 164 | 25 | 33 | 53 | 0 |
| 1 | 161 | 174 | 23 | 41 | 67 | 0 |
| 2 | 65 | 79 | 6 | 16 | 12 | 0 |
| 3 | 78 | 98 | 11 | 22 | 22 | 0 |
| 4 | 0 | 0 | 0 | 0 | 38 | 0 |
| 5 | 0 | 0 | 0 | 0 | 54 | 0 |
| 6 | 0 | 1 | 0 | 0 | 80 | 0 |
| 7 | 3 | 5 | 0 | 0 | 4 | 0 |
| 8 | 3 | 6 | 0 | 0 | 4 | 0 |
| 9 | 0 | 1 | 0 | 0 | 63 | 0 |
| 10 | 72 | 33 | 6 | 2 | 33 | 0 |
| 11 | 91 | 32 | 8 | 5 | 26 | 0 |
| 12 | 102 | 45 | 10 | 4 | 34 | 0 |
| 13 | 0 | 0 | 0 | 0 | 5 | 0 |
| 14 | 37 | 22 | 21 | 4 | 12 | 0 |
| 15 | 42 | 21 | 25 | 5 | 18 | 0 |
| 16 | 39 | 31 | 22 | 7 | 20 | 0 |
| 17 | 0 | 0 | 0 | 0 | 5 | 0 |
| 18 | 102 | 69 | 10 | 10 | 66 | 0 |
| 19 | 117 | 81 | 16 | 15 | 42 | 0 |
| 20 | 131 | 55 | 20 | 18 | 31 | 0 |
| 21 | 106 | 43 | 19 | 18 | 8 | 0 |
| 22 | 0 | 0 | 0 | 0 | 6 | 0 |
| 23 | 365 | 209 | 19 | 32 | 179 | 0 |
| 24 | 350 | 189 | 20 | 41 | 150 | 0 |
| 25 | 0 | 0 | 0 | 0 | 29 | 0 |

**Board TME cell 구성 확인**
| Sample | B cell | Mixed T/neutrophil-like | Mixed myeloid | Mono/Macro/DC | NK cell | Neutrophil-like | T cell | Unresolved |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 71 | 200 | 374 | 415 | 53 | 74 | 335 | 588 |
| 1 | 68 | 215 | 374 | 479 | 77 | 101 | 370 | 646 |
| 2 | 39 | 131 | 166 | 184 | 43 | 118 | 207 | 282 |
| 3 | 56 | 132 | 199 | 242 | 35 | 105 | 250 | 342 |
| 4 | 20 | 140 | 231 | 2 | 212 | 630 | 501 | 5 |
| 5 | 24 | 161 | 318 | 6 | 323 | 733 | 644 | 5 |
| 6 | 21 | 195 | 316 | 15 | 297 | 756 | 693 | 2 |
| 7 | 15 | 20 | 22 | 10 | 1 | 9 | 38 | 79 |
| 8 | 8 | 13 | 12 | 14 | 2 | 8 | 34 | 80 |
| 9 | 30 | 170 | 230 | 2 | 126 | 2113 | 1076 | 5 |
| 10 | 900 | 202 | 180 | 139 | 60 | 181 | 582 | 423 |
| 11 | 994 | 193 | 172 | 167 | 60 | 212 | 631 | 434 |
| 12 | 957 | 184 | 214 | 183 | 67 | 161 | 549 | 524 |
| 13 | 16 | 83 | 64 | 0 | 102 | 477 | 232 | 9 |
| 14 | 55 | 300 | 67 | 100 | 122 | 7 | 648 | 97 |
| 15 | 45 | 238 | 106 | 108 | 104 | 5 | 589 | 100 |
| 16 | 45 | 326 | 101 | 129 | 121 | 11 | 727 | 115 |
| 17 | 1 | 46 | 38 | 0 | 66 | 130 | 102 | 3 |
| 18 | 158 | 45 | 112 | 268 | 3 | 1 | 166 | 463 |
| 19 | 377 | 177 | 168 | 279 | 54 | 10 | 445 | 547 |
| 20 | 325 | 339 | 168 | 269 | 64 | 23 | 732 | 445 |
| 21 | 264 | 342 | 147 | 206 | 69 | 12 | 704 | 417 |
| 22 | 11 | 8 | 41 | 0 | 14 | 122 | 85 | 8 |
| 23 | 45 | 88 | 451 | 807 | 28 | 499 | 163 | 474 |
| 24 | 43 | 79 | 424 | 779 | 26 | 329 | 129 | 466 |
| 25 | 3 | 33 | 71 | 0 | 14 | 332 | 141 | 6 |

Broad celltype composition과 TAM celltype composition을 함께 비교한 결과,  
Sample 0–3, 10–12, 18–24에서는 전체 TME 내에서 Mo/Mac/DC 또는 mixed myeloid compartment가 일정 수준 이상 관찰되었으며 macrophage/TAM subset 내부에서도 C1QC-associated TAM, SPP1-associated TAM, ISG15-associated TAM 등 canonical TAM subtype이 함께 확인되었다.

반면 sample 4, 5, 6, 9, 13, 17, 22, 25에서는 broad cell type composition상 Neutrophil-like 또는 mixed myeloid/T-neutrophil-like compartment가 상대적으로 두드러졌고, TAM subtype composition에서는 canonical C1QC/SPP1/ISG15-associated TAM이 거의 관찰되지 않았다. 이들 sample에서 검출된 macrophage/myeloid subset은 대부분 FCN1+ monocyte-like / inflammatory myeloid population으로 구성되었다.

<phase 2a-3 tme broad celltype bar plot 첨부>
![Phase2a TAM Composition](docs/figures/phase2a_tam_composition.png)
해당 bar plot을 통해 알 수 있는 점은 단순히 C1QC가 많다는 것이 아닌, 같은 폐암 환자라도 TME 구성 자체가 매우 다르다는 것이다.
이는 폐암 환자 간의 면역 미세환경의 높은 heterogeneity를 시사한다.

**>>phase 2-a3 tme composition에 tam stacked bar plot 부분 코드 커밋 안됐다 확인하고 수정 후 readme 추가<<**

---

### Key observations

**>> 마찬가지로 추가 후 수정 <<**

- C1QC-associated TAM은 대부분의 sample에서 가장 높은 비율(28~44%)로 관찰되었으며, GSE127465 폐암 데이터에서 dominant한 TAM state임을 확인하였다.  
- SPP1+ TAM은 전체적으로 낮은 비율(7~15%)로 sample 간 편차가 적었다.  
- C1QC/SPP1 mixed-signature TAM은 sample에 따라 0~17%까지 편차가 크며, 특정 sample에 집중되는 패턴이 관찰되었다.  
- Sample 간 TAM composition은 상당한 heterogeneity를 보였으며, 동일한 폐암(NSCLC) 환자라도 TME 구성이 크게 다름을 확인하였다.  
- SPP1+ TAM core는 reference signature 9개 중 7개(77.8%)가 top 50 DEG에 재현되었으며, direct comparison(DEG-B)에서도 transcriptional 분리가 유지되었다.  
- 기존 SPP1+ TAM(tentative)는 DEG-C 검증 결과 C1QC/SPP1 mixed-signature TAM으로 재분류되었다.  
- 특정 sample(4, 5, 6, 9, 13, 17, 22, 25)은 전체 TME에서 macrophage 비율이 10% 미만인 macrophage-poor sample로 확인되었으며, 이는 annotation 한계가 아닌 환자 간 TME 구성의 실질적 이질성을 반영한다.  
- 현재 정의한 subtype(C1QC/SPP1)만으로 모든 macrophage cluster를 설명할 수는 없었으며, Unresolved population 등 추가적인 macrophage state가 존재할 가능성을 확인하였다.  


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
| UCEC |	20.6 |	7.6 |	46.2	| 25.6	| 4194 |

**Stacked bar Plot 주요 결과**
- LYM: ISG15+ TAM 90.1% - 다른 암종과 뚜렷하게 구분
- MYE, PAAD: C1QC+ TAM 우세
- OV-FTC, PAAD: C1QC+ + SPP1+ 공존
- ESCA, KIDNEY: Other Macrophage 비중 높음
- THCA, UCEC: 세 subtype + Other 모두 관찰

![TAM_composition_Stacked_bar_Plot](docs/figures/phase2b_TAM_composition_stackbarplot.png)

**UpSet Plot 주요 결과**
- C1QC+ TAM - 8개 암종 전부 존재 (보편적 패턴)
- SPP1+ TAM - 4개 암종에만 존재 (OV-FTC, PAAD, THCA, UCEC)
- ISG15+ TAM - 3개 암종에만 존재 (LYM 90.1%, THCA, UCEC)
- GSE127465 단일 폐암 코호트에서는 ISG15-associated population이 명확히 분리되지 않았으나, 별도 pan-cancer annotation 기반 분석에서는 ISG15 label을 포함한 macrophage population이 일부 암종에서 관찰되었다.  
 => 이는 코호트·암종·annotation 기준에 따라 ISG15-associated signal의 관찰 양상이 달라질 수 있음을 시사한다.  

![TAM_composition_UpSet Plot](docs/figures/phase2b_TAM_composition_upset_plot.png)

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

![C1QC_score_by_Cancer_Type](docs/figures/phase2b_subtype_score_violon_c1qc.png)
![SPP1_score_by_Cancer_Type](docs/figures/phase2b_subtype_score_violon_spp1.png)
![ISG15_score_by_Cancer_Type]
(docs/figures/phase2b_subtype_score_violon_isg15.png)

### 결과 분석
각 암종의 macrophage population은 평균적으로 어떤 TAM marker program이 강한지 알아보기 위해 해당 plot들을 그려보았다.  
- C1QC: KIDNEY, OV-FTC, PAAD에서는 높게 나타나지만 세가지 cell중에서 음수로 측정된 점수들이 유독 낮았다. 특정 암종에서만 제한적인 발현량을 가지는 것으로 예상된다.
- SPP1: 가장 score가 높은 암이 PAAD로 0.695정도이다. 별로 눈에 띌만한 결과는 아니다.
- ISG15: LYM만이 1점대 이상으로 높게 나타났다. 나머지는 거의 비슷하게 낮게 분포한다.  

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

**Score-based TAM Marker Presence UpSet plot 주요 결과**

![Score-based TAM Marker Program Presence](docs/figures/phase2b_score_based_TAM_marker_upset_plot.png)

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
QC → Normalization → HVG 선택 → PCA → UMAP → Clustering
       ↓
세포 타입 annotation (Marker gene 기반)
       ↓
[phase 2a]TAM 서브타입 세분화 (C1QC-associated / SPP1-associated / tentative)
       ↓
marker expression 기반 subtype 검토 (dotplot, UMAP, gene score)
       ↓
DEG 분석 (Wilcoxon)
       ↓
Supplementary Table S3 signature validation
       ↓
Tentative subtype 통합 및 TAM composition 분석
       ↓
TME 세포 구성 분석 (샘플별 / 암종별 TAM 비율)
       ↓
[phase 2b] 다암종 확장 (GSE154763, 8개 암종)
       ↓
UpSet plot — 암종별 TAM subtype 조합 패턴 시각화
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
scrna-cancer-immunology/
├── README.md
├── requirements.txt
├── .gitignore
├── docs/
│   ├── bioinformatics_concepts.md       ← 용어정리
│   └── environment.md
├── phase0_basics/
│   ├── data/
│   │   └── pbmc3k_raw.h5ad
│   └── 01_pbmc_tutorial.ipynb           ← Scanpy 기초 파이프라인 실습
├── phase1_scrna/
│   ├── dataset/
│   │   ├── GSE127465_gene_names_human_41861.tsv
│   │   └── GSE127465_RAW/               ← raw tsv 파일들
│   ├── 01_geo_pipeline.ipynb            ← GEO 실데이터 전처리 파이프라인
│   └── 02_troubleshooting_log.ipynb     ← phase1 트러블슈팅 로그
├── phase2_analysis/
│   ├── 01_myeloid_subset.ipynb       ← 골수계 서브셋팅 + TAM annotation (2a)
│   ├── 02_DEG_analysis.ipynb         ← DEG + overlap 확인 + dotplot (2a)
│   ├── 03_TME_composition.ipynb      ← TME 구성 분석 (2a)
│   ├── 04_pancancer_TAM_validation.ipynb  ← pan-cancer annotation + marker score validation (2b)
│   ├── 05_immune_ecosystem.ipynb
│   └── 06_troubleshooting_log.ipynb  ← phase2 트러블슈팅 로그
└── phase3_project/
    ├── 01_visium_preprocessing.ipynb    ← Visium paired 데이터 로드 + QC
    ├── 02_spatial_tam_scoring.ipynb     ← spot별 C1QC / SPP1 score 계산
    ├── 03_he_feature_extraction.ipynb   ← H&E 패치 → DINOv2 feature 추출
    ├── 04_integration_analysis.ipynb    ← gene score × morphological feature 상관 분석
    ├── 05_spatial_visualization.ipynb   ← TAM subtype 공간 분포 시각화
    ├── src/
    │   ├── spatial_preprocess.py
    │   ├── tam_scoring.py
    │   ├── annotation.py
    │   ├── image_features.py            ← DINOv2 feature 추출 (pretrained)      
    │   └── visualization.py
    └── results/
        └── figures/
```
---

# Data
이 프로젝트는 GEO 공개 데이터를 사용합니다.

| 소스 | 데이터셋 | 내용 | Phase |
|------|----------|------|-------|
| GEO (NCBI) | GSE127465 | 폐암 tumor-infiltrating immune cells scRNA-seq | Phase 1~2a |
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

# Notes
- 바이오 용어 단어장: See [docs/bioinformatics_concepts.md](docs/bioinformatics_concepts.md)
