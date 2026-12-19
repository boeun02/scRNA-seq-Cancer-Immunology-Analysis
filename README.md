# scRNA-seq Cancer Immunology Analysis

scRNA-seq and spatial transcriptomics analysis of tumor-associated macrophage (TAM) programs in the NSCLC tumor microenvironment

---

## Key Findings
- **세 TAM state의 구분 (Phase 2a)**: C1QC/SPP1/ISG15-associated TAM은 앵커 논문 signature와 각각 14/25, 8/25, 15/25 overlap을 보였고, 초기 분류에 쓴 marker를 제외해도 우연 기대값을 크게 넘었다. TAM 간 직접 비교에서도 각자의 program이 유지되었다.
- **독립 데이터에서의 재현 (Phase 2b)**: 폐암에서 만든 signature가 8개 암종(GSE154763)의 원저자 라벨 그룹 15개 중 12개를 같은 암종 안에서 1위로 다시 찾았다(SPP1 4/4, ISG15 3/3).
- **ISG15 TAM과 lymphoid 생태계 (Phase 2c)**: sample 단위에서 FDR을 통과한 연관은 모두 ISG15 TAM이었다(T cell r = 0.835, BH-adjusted p = 0.0035). 환자를 한 명씩 제외해도 방향이 유지되었다.
- **공간에서의 위치 (Phase 3)**: spot 단위에서 ISG15 TAM은 TAM 중 T cell과 가장 강하게 공존했고(환자 중앙값 0.56, 8/8명 양수), SPP1 TAM은 TAM 중 종양에 가장 가까웠다(8/8명, p ≈ 0.008).
- **TAM 내부 C1q–IFN 관계 (Phase 4)**: 사전에 세운 가설(C1q ~ IFN-I 음의 상관)은 지지되지 않았고, 주 분석과 민감도 분석 7종 모두에서 subtype 전반의 일관된 관계는 확인되지 않았다. 환자 6명 설계의 검출력 한계를 함께 고려해야 한다.

---

## Research Question
> **Phase 1** — 공개 데이터(GSE127465)를 raw부터 직접 전처리하여 폐암 종양 내 면역세포를 annotation할 수 있는가?

> **Phase 2a** — 폐암 TME의 macrophage는 C1QC / SPP1 / ISG15-associated TAM으로 구별되는가? 이 구분은 순환 논리 없이 독립된 근거로 뒷받침되는가?

> **Phase 2b** — 이 TAM 구분은 다른 데이터셋(8개 암종, GSE154763)에서도 재현되는가?

> **Phase 2c** — sample 간 TAM subtype 구성의 차이는 전체 면역세포 구성의 차이와 연관되는가?

> **Phase 3** — 세 TAM program은 종양 조직 안에서 서로 다른 위치에 있으며, 어떤 세포와 같은 공간에 공존하는가? Phase 2c의 sample 단위 연관은 spot 단위 공존으로도 나타나는가?

> **Phase 4** — 같은 TAM 세포 안에서 C1q 프로그램과 IFN 프로그램은 함께 켜지는가, 서로 배타적인가? 이 관계는 TAM subtype마다 다른가?

---

## Background
- 종양 연관 대식세포(TAM)는 종양 미세환경(TME)에서 가장 많은 면역세포 중 하나이며, 면역치료 반응에 영향을 주는 이질적인 집단이다.
- 단일세포 연구들은 TAM을 C1QC⁺(조직 상주 계열), SPP1⁺(단핵구 유래, 종양 촉진 성향), ISG15⁺(interferon 반응) 등의 program으로 나누어 왔다(Zhang et al., 2020; Cheng et al., 2021). 특히 CXCL9와 SPP1의 대비는 종양의 면역 상태와 예후를 가르는 축으로 보고되었다(Bill et al., 2023).
- 그러나 scRNA-seq는 조직을 해리하는 과정에서 세포의 위치 정보를 잃는다. 반대로 spatial transcriptomics(Visium)는 위치를 보존하지만 spot 하나에 여러 세포가 섞인다. 본 프로젝트는 scRNA-seq로 TAM program을 정의하고, 이를 reference로 Visium 데이터를 분해(deconvolution)하여 두 해상도를 연결한다. 
- 마지막으로 TAM의 대표 기능 축인 보체 C1q(면역 복합체·사멸세포 정리)와 interferon 반응(면역 활성화)이 같은 TAM 안에서 어떤 관계에 있는지 본다.

---

## Methodology

### Phase 1 — 전처리 & Cell-type annotation (GSE127465)
1. QC / Normalization / HVG / PCA / Harmony / UMAP / Leiden
2. Broad annotation (Zilionis Fig 1E marker) → Mo/Mø/DC 후보 추출
3. Fig 5B score로 재정제 → Mac_like 확정

⬇️

### Phase 2a — TAM subtype 정의 & 검증 (GSE127465)
1. Mac_like 재클러스터링 → gene-set score로 초기 annotation
2. DEG-A (vs-rest) + Table S3 signature overlap (hypergeometric, 분류 marker 제외 민감도)
3. 원저자 라벨 대조 → 최종 annotation (C1QC / SPP1 / ISG15 + 비-TAM 2종)
4. DEG-B (canonical TAM 간 pairwise 비교)
5. sample별 TME 조성 (blood = negative control)

⬇️

### Phase 2b — Pan-cancer 재현 (GSE154763, 8개 암종)
1. tumor macrophage 추출 → 원저자 라벨 기반 암종별 분포
2. 폐암 DEG-A signature로 점수화 → 암종 내 라벨 그룹 순위로 독립 재현 판정

⬇️

### Phase 2c — Sample-level immune ecosystem (GSE127465, tumor 16 sample / 6명)
1. TAM subtype × 면역세포 조성
2. Spearman → permutation (10k) → BH-FDR
3. leave-one-patient-out → ISG15/SPP1 log-ratio (post hoc)

⬇️

### Phase 3 — Spatial 분석 (E-MTAB-13530 Visium, tumor 18 section / 8명)
1. reference 재구성 (tumor-only, 40,954 cells / 20 types) + Visium QC
2. cell2location (Step A: NB regression → Step B: spatial mapping)
3. deconvolution sanity check
4. TAM 3종 공간 분포 지도 → 가설 (정성)
5. 부분 Spearman (밀도 통제) → 환자 8명 판정 (정량)

⬇️

### Phase 4a — C1q / IFN gene set 정의 & 점수화 (GSE127465, tumor 6명 / 3,612 TAM)
1. 대조 유전자로 검출 기준(0.8% / 12.6%) 사전 설정 → subtype별 적용
2. C1q 세트(C1QA/B/C, IFN 유도 유전자 C2 제외) + Hallmark IFN-α / IFN-γ 세트
3. `score_genes` 점수화 (민감도: IFN 축만 UCell)
4. depth(total_counts) 의존성 확인 → 이후 모든 상관에서 통제
5. IFN-α ~ IFN-γ 분리 가능성 판정 (|ρ| > 0.7) → C1QC는 분리, SPP1·ISG15는 IFN 한 축

⬇️

### Phase 4b — TAM subtype 내 C1q ~ IFN 상관
1. subtype × 환자별 Spearman 부분상관 (depth 통제)
2. 환자별 ρ → Wilcoxon 부호순위 → 4개 검정 BH
3. 민감도: Fisher z 메타분석, C1q + C2, calling marker 제거, subtype별 규칙, UCell, 차집합 세트, 세트 크기 맞춤 (1,000회)

---

# Phase 1: 전처리 및 Macrophage Input 구축

GSE127465 (Zilionis 2019, NSCLC, inDrop; 26 samples, tumor + blood)를 QC 후 44,860 cells로 정리하고, 표준 파이프라인(normalization → HVG → PCA → Harmony → Leiden)으로 broad cell type을 annotation하였다.  

이후 Neutrophil-like를 포함한 myeloid 계열 cluster 4개(16,728 cells)를 후보로 넓게 추출해 재클러스터링하고, 원 논문 Figure 5B의 reference state(hMono / hMac / hMonoDC) score로 `Mono_like` / `Mac_like` / `MonoDC_like`를 구분하였다.  
이때 Phase 2와 순환이 생기지 않도록 TAM subtype 핵심 유전자(C1QC, SPP1, ISG15 등)는 reference signature에서 제외하였다.  
최종 `Mac_like` 4,965 cells를 Phase 2 TAM subtype 분석의 input으로 사용하였다.  

![Phase1 Broad Cell-Type Annotation](docs/figures/phase1_broad_celltype_annotation.png)

상세 과정은 `phase1_scrna/01_geo_pipeline.ipynb`(전처리·broad annotation), `02_macrophage_input_construction.ipynb`(Mac_like 추출), `03_qc_threshold_validation.ipynb`(QC 임계값 검증) 참고.

---

# Phase 2: Macrophage-Associated Immune State Analysis

앵커 논문(Nguyen et al., *Cancer Immunol Res* 2026)의 pan-cancer macrophage lineage 분류를 참조하여, GSE127465 폐암 데이터에서 C1QC-, SPP1-, ISG15-associated TAM program을 정의·검증하고, 별도 pan-cancer 데이터(GSE154763)에서 이 구분이 원저자 라벨과 독립적으로 재현되는지 확인하였다.

> 데이터 원논문: Zilionis et al., *Immunity* 2019 (GSE127465) / 앵커 논문: Nguyen TDT et al., *Cancer Immunol Res* 2026;14:350–66

---

## Phase 2a-1. 초기 TAM subtype calling

Phase 1에서 정제된 `Mac_like` 세포(4,965 cells)만 대상으로 HVG(2,000, batch_key=sample) / PCA(n_pcs=10) / Harmony(sample) / Leiden을 다시 수행하였다. 전체 데이터 임베딩에서는 TAM subtype 신호가 major lineage 분산에 묻히기 때문이다.
Leiden resolution은 0.1~1.0에서 silhouette score로 비교하였고(0.1이 가장 높지만 2개 cluster로 과도하게 coarse), fragmentation과의 균형을 고려해 **0.4(8개 cluster)** 를 선택하였다.  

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

(universe = 41,861 genes, 우연 기대 overlap ≈ 0.02–0.03개. universe를 macrophage 발현 유전자 27,761개로 바꿔도 결론 동일. 전체 결과: `docs/results/tam_signature_overlap_hypergeom.csv`)

**순환 검증:** 초기 calling에 사용한 marker 21개는 이름을 붙일 때 쓴 유전자라 DEG에서 다시 나오는 것이 당연하다. 이를 DEG 리스트·signature·universe에서 모두 제외해도 overlap은 기대값을 크게 상회하여, 선택한 marker 밖에서도 앵커 논문과 같은 program이 관찰됨을 확인하였다.  

**재해석된 population**
- **FCN1+ monocyte-like / inflammatory myeloid** (초기 `Unresolved TAM-like`): 4개 TAM signature 어느 것과도 overlap이 없었고, 상위 DEG(FCN1, S100A12, S100A8, CX3CR1, SELL)가 monocyte-like program을 보여 canonical TAM 비교에서 제외하였다. 제외 기준은 조직 유래(blood)가 아니라 세포 정체성이다. 이 집단의 약 74%는 tumor 샘플에서 왔지만(Phase 2a-3), 단핵구에 가까운 상태라 TAM subtype 분류 대상이 아니라고 보았다.  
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

(총 4,965 cells. 재명명 라벨은 `GSE127465_mac_phase2a_deg_revised.h5ad`에 별도 컬럼으로 저장. Phase 2c·3·4는 기존 `tam_subtype_final` 기준이며, 바뀐 것은 FABP4⁺ tMac7-like의 이름뿐이다)

![Final TAM annotation](docs/figures/phase2_02_tam_subtype_revised_umap.png)

### 한계
- DEG는 세포 단위 Wilcoxon이라 p값이 환자 수준 효과를 반영하지 않는다 (pseudoreplication; Squair et al., 2021).
- hypergeometric은 유전자 간 독립을 가정하지만 같은 신호로 함께 움직이는 유전자가 있어 p값의 절대 크기는 과장될 수 있다.
- C1QC 상위 DEG에 해리 스트레스 관련 즉시초기유전자(EGR1, JUN, FOS)가 포함된다 (van den Brink et al., 2017).
- ISG15-associated TAM은 261 cells로 작다.

---

## Phase 2a-3. Sample-level TAM composition & TME 구성 분석

`tam_subtype_final` 기준으로 sample별 TAM composition을, `broad_celltype` 기준으로 전체 TME composition을 계산하고, 각 sample의 조직(tumor/blood)과 환자 정보에 매핑하여 비교하였다.  
annotation 이후의 비율 계산이므로 이 단계에서 새로운 상태가 발견되지는 않으며, 목적은 정의된 subtype이 sample과 환자에 따라 어떻게 분포하는지 확인하는 것이다.  

**blood 샘플 (negative control)**
- blood 샘플 8개(p1b1–3, p2b1, p3b1, p4b1, p6b1, p7b1)는 broad 수준에서 Neutrophil-like와 NK cell이 두드러지고 Mono/Macro/DC(0–15개)와 Unresolved(2–9개)가 거의 없었으며, macrophage subset에 들어온 소수의 세포는 98–100%가 FCN1+ monocyte-like였다.
- annotation에는 조직 정보를 쓰지 않았으므로, 이는 broad lineage annotation이 tumor/blood 차이와 일관됨을 보여주는 독립적인 확인이다. blood 샘플은 TME가 아니므로 TAM composition 해석에서 제외한다.
- FCN1+ monocyte-like 1,061개 중 blood 유래는 약 26%(280개)이고, 나머지는 tumor 샘플에서 관찰되었다.

**tumor 샘플: 환자 간 차이**
- tumor 샘플은 환자 7명(p1–p7)에서 18개이며, 같은 환자의 샘플끼리는 broad composition과 TAM composition이 거의 같았다. 따라서 샘플 간 차이의 대부분은 환자 간 차이다.
- broad 구성: p3는 B cell 비중이 높았고, p7은 Mono/Macro/DC·Mixed myeloid 비중이 높았다.
- TAM 구성: C1QC-associated TAM이 대부분 환자에서 가장 많았고, p1은 SPP1-associated TAM이 비슷하거나 약간 높았다. ISG15-associated TAM은 p4에서만 약 20%였고 나머지 환자는 2–10%였다. FABP4⁺ tMac7-like는 환자별로 약 1–10%였다.
- p2 tumor 샘플 2개는 macrophage subset이 12, 13개(그중 canonical TAM 8, 9개)뿐이라 비율 해석에서 제외한다. 세포 1개가 비율을 약 8%p 움직이는 수준이기 때문이다. 나머지 tumor 샘플 16개는 최소 96개(canonical TAM 최소 80개)로 간격이 크다. 컷오프 숫자를 미리 정한 것은 아니며, 이 간격을 근거로 판단하였다.

![Overall TME Broad Cell-Type Composition](docs/figures/phase2_03_overall_tme_broad_celltype_composition_plot.png)
![TAM Subtype Composition Stacked Bar Plot](docs/figures/phase2_03_tam_subtype_composition_stackedbarplot.png)
(왼쪽: tumor 18개를 환자 순서로 정렬, 오른쪽: blood 8개(negative control). 막대 위 숫자는 세포 수이며, 흐리게 표시한 p2 tumor는 비율 해석에서 제외)

**한계와 다음 단계로의 연결**
- **독립 단위:** 독립 단위는 tumor 샘플이 아니라 환자(유효 6명: p1, p3–p7)다. 이 composition을 입력으로 하는 Phase 2c 상관 분석에서 이 문제를 함께 다룬다.
- **분모 문제:** broad 비율의 분모에 Unresolved(종양·상피세포 포함)가 들어 있어, 종양세포가 많은 샘플은 면역세포 비율이 낮게 보일 수 있다. 같은 종류의 문제는 Phase 2c(비율 간 상관)와 Phase 3(spot 단위 TAM 양이 대식세포 밀도에 따라 함께 변함)에서도 나타나며, Limitations에서 함께 정리한다.
- **시각적 비교:** broad composition과 TAM composition의 대응은 그림으로 비교한 것이며, 통계적 관계는 Phase 2c에서 검정한다.
- **임상 정보 없음:** 생존, 치료 반응 정보가 없어 예후와 연결할 수 없다.

---

## Phase 2b. Pan-cancer TAM subtype 재현 (Data — GSE154763, 8개 암종)

GSE154763(Cheng et al., 2021)은 8개 암종의 myeloid cell과 원저자 annotation(`MajorCluster`)을 제공한다. 따라서 새로 QC·clustering하지 않고, 제공된 normalized expression과 annotation을 사용하였다.  
일부 암종에는 정상 조직(N)·혈액(P) 대식세포가 섞여 있어(ESCA는 macrophage의 54%가 정상 조직 유래), **tumor(T) macrophage만** 분석하였다.  

### A. Annotation 기반 분포

`MajorCluster` 이름에 C1QC / SPP1 / ISG15가 들어간 cluster를 해당 subtype으로 매핑하고, 나머지(NLRP3, IL1B, GPNMB, LYVE1, FN1, INHBA)는 Other Macrophage로 두었다. 라벨 자체가 marker 이름에서 나왔으므로, 이 단계는 분포 확인이지 검증이 아니다.  

각 암종의 macrophage 안에서의 비율이다(전체 세포 대비 아님). 아래에서 어떤 subtype이 "없다"는 것은 그 이름의 cluster가 원저자 annotation에 없다는 뜻이며, 해당 program 자체가 존재하지 않는다는 뜻은 아니다.  

- **C1QC+ TAM**: 8개 암종 모두 존재. MYE(86.9%), PAAD(72.1%), OV-FTC(58.8%)에서 가장 많았다.
- **SPP1+ TAM**: 4개 암종에만 cluster가 있음. OV-FTC(41.2%), UCEC(36.9%), PAAD(27.9%), THCA(16.9%).
- **ISG15+ TAM**: 3개 암종에만 cluster가 있음. LYM(90.1%), UCEC(10.9%), THCA(4.1%). LYM에서는 환자 3명 모두 87–93%였다. 단, LYM(림프종)과 MYE(골수종)는 혈액암이라 상피 유래 고형암인 나머지 6개 암종과 미세환경 자체가 다르다. LYM의 높은 ISG15 비율은 림프계 종양의 IFN 환경을 반영했을 가능성이 있어, 고형암으로 일반화하지 않는다.
- **Other Macrophage**: KIDNEY(81.1%), THCA(64.2%), ESCA(55.2%)에서 비중이 컸다.

![TAM_composition_Stacked_bar_Plot](docs/figures/phase2_04_tam_subtype_composition_by_cancertype_plot.png)
![TAM_composition_UpSet_Plot](docs/figures/phase2_04_tam_subtype_composition_by_cancertype_upsetplot.png)

### B. 폐암 signature 기반 독립 재현

A는 원저자 라벨에 의존한다. 라벨과 무관하게 같은 subtype을 찾을 수 있는지 확인하기 위해, Phase 2a의 GSE127465 DEG-A 상위 25개 유전자로 C1QC / SPP1 / ISG15 signature를 만들어 GSE154763 tumor macrophage에 점수를 매겼다(`score_genes`, Tirosh et al., 2016; `random_state=42`).  
- ribosomal(RPL/RPS)·mitochondrial(MT-) 유전자와 해리 스트레스 즉시초기유전자(EGR1, JUN, FOS 등; van den Brink et al., 2017)는 제외하였다.
- GSE154763은 SELENOP의 옛 기호 SEPP1을 사용하므로 대체하였다.

signature(폐암 데이터)와 라벨(Cheng 2021 annotation)은 서로 독립적으로 만들어졌다. 같은 암종 안에서 **라벨 그룹이 자기 이름의 점수에서 1위인지**로 재현 여부를 판정하였다.

| Subtype | 자기 점수 1위 / 라벨 그룹 수 |
|---|---|
| SPP1+ TAM | 4 / 4 |
| ISG15+ TAM | 3 / 3 |
| C1QC+ TAM | 5 / 8 |
| **합계** | **12 / 15** |

- C1QC+ TAM이 2위였던 3개 암종(ESCA, THCA, UCEC)에서는 모두 같은 암종의 **LYVE1 cluster**가 1위였다. LYVE1은 조직 상주 대식세포 marker로, C1QC+ TAM을 상주 계열로 본 앵커 논문(Nguyen et al., 2026)과 일관되게 C1QC signature가 상주 대식세포 program을 함께 반영하는 것으로 보인다.
- SPP1 cluster가 없는 ESCA·KIDNEY에서는 각각 **INHBA, FN1 cluster**가 SPP1 점수 1위였다. SPP1+ TAM이 없을 때 FN1⁺·INHBA⁺ TAM이 비슷한 program을 보인다는 앵커 논문의 보고와 일관된다.
- 민감도 분석: SPP1 signature에서 해당과정 유전자를 제외해도 결론은 같았다.

> **한계**
> - LYM, MYE, OV-FTC, PAAD는 macrophage 그룹이 2개뿐이라 1위의 의미가 약하다. 판별력은 그룹이 4–6개인 ESCA, KIDNEY, THCA, UCEC에서 더 신뢰할 수 있다.
> - signature가 폐암에서 만들어졌으므로 암종 고유의 macrophage 특성은 반영하지 못한다.
> - 암종별 환자 수가 2명(OV-FTC)–10명(THCA)으로 달라, 환자 수가 적은 암종은 암종 전체의 특성으로 일반화하기 어렵다.

---

## Phase 2c. Sample-level Immune Ecosystem 연관 분석 (Data — GSE127465)

Phase 2a에서는 macrophage/TAM subset 내부의 subtype을, Phase 2b에서는 pan-cancer 코호트에서의 재현성을 확인하였다. Phase 2c에서는 질문을 sample level로 확장하여, **sample별 TAM/myeloid subtype 구성이 전체 면역세포 구성과 연관되는지** 탐색하였다.

**분석 대상 및 방법**
- 26개 sample 중 blood 샘플 8개(4, 5, 6, 9, 13, 17, 22, 25)와 p2의 sample 2개(7, 8; macrophage subset 12, 13개 중 canonical TAM 8, 9개, 나머지 sample은 canonical TAM 최소 80개)를 제외하여 **최종 16개 sample(환자 6명)**을 사용하였다.
- TAM/myeloid subtype 5종(C1QC-/SPP1-/ISG15-associated TAM, FABP4⁺ tMac7-like, FCN1⁺ monocyte-like) × 면역세포 7종(B, T, NK, Neutrophil, Mixed T/neutrophil, Mono/Macro/DC, Mixed myeloid) = **35개 조합**에 대해 **Spearman correlation**을 계산하였다. 면역세포 비율은 면역세포만 분모로 계산하였다(`Unresolved` 제외).
- n = 16에서는 `spearmanr`의 근사 p값이 부정확할 수 있으므로, TAM 비율을 sample 사이에서 10,000회 무작위로 섞는 **permutation test**(`random_state=42`)로 p값을 산출하였다.
- 35개 조합 전체에 **Benjamini–Hochberg FDR correction**(Benjamini & Hochberg, 1995)을 적용하였다.

**FDR 보정 후 유의한 결과 (전부 ISG15-associated TAM에서만 관찰됨)**

| 면역세포 | Spearman r | p (permutation) | BH-adjusted p (FDR) |
|---|---|---|---|
| T | 0.835 | < 0.001 | 0.0035 |
| Mixed T/neutrophil | 0.818 | 0.0003 | 0.0052 |
| Neutrophil | −0.718 | 0.0015 | 0.0175 |
| NK | 0.706 | 0.0025 | 0.0219 |

ISG15-associated TAM이 많은 sample은 T·NK가 많고 Neutrophil이 적었다.  

그 외 9개 조합 — C1QC(vs B, r = 0.538 / vs NK, r = −0.506), SPP1(vs Mixed myeloid, r = 0.629 / vs Mono/Macro/DC, r = 0.571 / vs T, r = −0.500), ISG15(vs Mixed myeloid, r = −0.576 / vs Mono/Macro/DC, r = −0.556), FCN1(vs Mixed T/neutrophil, r = −0.632 / vs NK, r = −0.585) — 은 permutation p < 0.05였으나 FDR 보정 후 유의하지 않았다. 이는 연관이 없다는 뜻이 아니라, n = 16에서 35개 조합을 보정한 조건에서는 확인되지 않았다는 뜻이다.

![Spearman Correlation Heatmap (별표: BH-adjusted p < 0.05)](docs/figures/phase2_05_spearman_correlation_tam_subtype_proportion_and_broad_immune_ecosystem.png)
![ISG15 TAM vs Immune Ecosystem Scatter Plots (FDR 통과 4쌍)](docs/figures/phase2_05_Selected_TAM_subtype_proportion_vs_broad_immune_ecosystem_proportion.png)

**견고성 확인: Leave-one-patient-out (LOPO)**

환자를 한 명씩 제외하고 Spearman r을 다시 계산하여, 결과가 특정 환자 한 명에 의해 만들어진 것인지 확인하였다. 제외 시 n이 줄어 p값은 약해지므로 r의 부호와 크기로 판단하였다. 계산은 35개 조합 전체에 같은 기준으로 하였고, 표에는 결론으로 주장하는 FDR 통과 4개와 비교용 1개(SPP1 × T)만 제시한다.  

| TAM | 면역세포 | 전체 r | p1 제외 | p3 제외 | p4 제외 | p5 제외 | p6 제외 | p7 제외 | 최소 \|r\| | 부호 유지 |
|---|---|---|---|---|---|---|---|---|---|---|
| ISG15 | T | 0.835 | 0.951 | 0.868 | **0.709** | 0.837 | 0.754 | 0.758 | 0.709 | ✓ |
| ISG15 | Mixed T/neutrophil | 0.818 | 0.958 | 0.879 | **0.676** | 0.824 | 0.727 | 0.727 | 0.676 | ✓ |
| ISG15 | Neutrophil | −0.718 | −0.629 | −0.692 | −0.681 | −0.965 | −0.714 | **−0.578** | 0.578 | ✓ |
| ISG15 | NK | 0.706 | 0.958 | 0.714 | **0.456** | 0.710 | 0.732 | 0.582 | 0.456 | ✓ |
| SPP1 | T *(FDR 미통과, 비교용)* | −0.500 | **−0.329** | −0.423 | −0.473 | −0.525 | −0.393 | −0.622 | 0.329 | ✓ |

굵은 글씨: |r|이 가장 크게 줄어든 환자 제외 조건. p2는 분석 대상에서 이미 제외되어 열이 없다.  

- ISG15 4개 조합은 어떤 환자를 제외해도 상관 방향이 유지되어, FDR 결과는 특정 환자 한 명이 만든 것이 아니다. T가 가장 견고했고(최저 r = 0.709), NK는 p4 제외 시 0.456으로 약해져 p4 의존성이 있다.
- SPP1 × T는 SPP1 우세 sample이 p1에 4개 몰려 있어 p1 의존성을 확인하였다. p1 제외 시 가장 크게 약해졌으나(−0.500 → −0.329) 어떤 환자를 제외해도 음의 상관이 유지되었다. 따라서 p1에 부분적으로 의존하나 p1만으로 만들어진 것은 아니며, FDR을 통과하지 못했으므로 방향 경향으로만 해석한다.

**탐색 분석: ISG15–SPP1 log-ratio**

ISG15 × T(+)와 SPP1 × T(−)는 따로 검정되었으므로, 두 비율을 log(ISG15 / SPP1) 하나로 합쳐 T 비율과의 상관을 한 번만 검정하였다(CXCL9:SPP1 polarity, Bill et al., 2023에서 착안). 결과 확인 후 설계한 post hoc 분석이며, Bill et al.은 대식세포 내 유전자 발현을, 본 분석은 subtype 비율을 사용하였다.  

| | Spearman r | p (permutation) | LOPO 최저 r |
|---|---|---|---|
| log(ISG15/SPP1) × T | 0.882 | < 0.001 | 0.797 (p4 제외) |
| ISG15 단독 × T | 0.835 | < 0.001 | 0.709 (p4 제외) |

ratio의 이점은 상관의 크기가 아니라 안정성에 있다. r은 0.835에서 0.882로 올랐지만 n = 16에서 이 차이는 구분하기 어렵고, LOPO 최저 r은 0.709에서 0.797로 높아져 환자 제외에 더 안정적이었다.  
양의 상관은 ISG15 비율이 SPP1보다 우세한 sample일수록 T 비율이 높다는 뜻이다(ISG15를 분자에 두었기 때문이며, 뒤집으면 r = −0.882). T 비율에 대해 ISG15는 +, SPP1은 − 방향이라 같은 축의 양 끝에 놓인다는 가설과 일관되지만, 이를 증명하지는 않는다.  

> **한계**
> - LOPO는 단일 환자 의존성만 확인하기에 독립 단위가 환자 6명이라는 근본 한계는 해결하지 못한다.
> - 면역세포 비율은 합이 1이므로, ISG15의 T·NK 양(+) 상관과 Neutrophil 음(−) 상관은 독립된 결과가 아니라 "lymphoid가 많고 myeloid가 적은 sample"이라는 하나의 축을 반영할 수 있다.
> - Mixed T/neutrophil은 복합 annotation이며, ISG15가 Neutrophil과는 음의 상관이므로 이 조합의 양의 상관은 주로 T 성분을 반영할 가능성이 크다.

---

# Phase 3. Visium Spatial Transcriptomics Analysis (Data — GSE127465, E-MTAB-13530)

Phase 2c에서 ISG15-associated TAM이 많은 sample은 T·NK 세포도 많았다. 하지만 sample 단위 상관은 두 세포가 같은 종양에 함께 많다는 것까지만 보여줄 뿐, 실제로 가까이 위치하는지는 알려주지 않는다.  
Phase 3에서는 이를 공간 수준에서 확인한다.  

GSE127465로 tumor-only reference(40,954 cells / 20 cell types)를 구성하고, cell2location(Kleshchevnikov et al., 2022)으로 cell type별 발현 signature를 학습시켜 NSCLC Visium 데이터(E-MTAB-13530, tumor 18 sections / 8명, 39,299 spots)에 deconvolution하였다. 이를 통해 각 spot의 cell type abundance를 추정하고, 세 TAM program이 조직 안에서 서로 다른 위치에 있는지와 어떤 세포와 공존하는지를 분석하였다.  

## Phase 3a-1. cell2location reference 구성
cell2location은 spot의 전체 세포 조성을 분해하므로, reference는 tumor 조직에 존재하는 세포 유형을 모두 포함해야 한다. 이를 위해 GSE127465를 raw부터 다시 구성하였다.
- blood library 8개 제거 (Visium은 tumor 절편)
- 원 논문 기준으로 QC 재수행(total counts ≥ 300, mito < 20%, Scrublet; Wolock et al., 2019) — Phase 1보다 완화하여 비면역 세포를 최대한 보존
- Phase 1에서 `Unresolved`로 묶었던 비면역 세포를 원저자 metadata로 복원(Malignant, Fibroblast, Endothelial 등). broad lineage 판정에는 일반적인 lineage marker를 쓰고, 폐 조직 세포 유형과의 일치는 Human Lung Cell Atlas(Travaglini et al., 2020)를 기준으로 확인하였다.
- **TAM 라벨**: Myeloid를 재클러스터링하여 lineage를 판정한 뒤, Phase 2에서 확정 TAM(C1QC/SPP1/ISG15)이었던 대식세포는 그 라벨을 그대로 이식하였다. 그 외 대식세포(Phase 2에 없던 세포, Phase 2에서 FCN1⁺였던 세포 등)는 kNN(k = 30, 확신도 ≥ 0.8)으로 라벨을 부여하고, 확신도 미달은 `Mac_other`로 두었다. 교차검증 정확도는 0.963(확신도 0.8 이상으로 분류된 67% 기준, 컷 적용 전 약 0.86)이나, 라벨이 있는 세포 기준이므로 새로 라벨을 받은 세포에서는 이보다 낮을 수 있다.

![Reference 전체 UMAP](docs/figures/phase3_00_reference_final_labels.png)
*Reference 전체 (40,954 cells): 최종 라벨 20종*

![Myeloid UMAP](docs/figures/phase3_00_myeloid_reclustering_umap.png)
*Myeloid만 (8,984 cells), 같은 UMAP을 색만 바꿔 두 번 그림: 위 = 1단계 lineage, 아래 = 대식세포를 TAM으로 나눈 최종 라벨*

상세 과정은 `phase3_project/00_reference_construction.ipynb` 참고.

## Phase 3a-2. E-MTAB-13530 Visium 전처리
E-MTAB-13530(De Zuani et al., *Nat Commun* 2024)은 NSCLC tumor 20 sections, adjacent lung 16 sections, healthy donor 4 sections로 구성된다. 연구 질문이 종양 내 TAM의 공간 분포이므로 **tumor section 20개(8명; LUAD 5, LUSC 3)**만 사용하였다.

원 논문의 cell2location 파이프라인을 따라 spot QC는 total UMI > 800 단일 컷오프를 적용하였다. mito 비율은 필터링하지 않았다. spot은 여러 세포가 섞인 값이라 세포 사멸로 바로 해석할 수 없고, mito가 높은 영역(괴사부 등)이 통째로 제거되는 공간 편향이 생길 수 있기 때문이다.  

필터 후 나머지 18개 section은 84–99%의 spot이 남았으나, P11_T3(60.1%)·P11_T4(53.8%)는 median UMI가 컷오프에 근접해 손실이 컸다. 공간 분석에서는 빠진 spot의 양보다 위치가 중요하므로(특정 영역이 통째로 빠지면 그 영역의 세포 구성 정보가 사라짐) dropped spot을 공간 좌표에 표시해 확인하였다. 두 section 모두 dropped spot이 조직 중심부에 뭉쳐 있어, 무작위 저품질이 아니라 영역 단위의 RNA 회수 실패로 판단하고 제외하였다.
- **독립 단위는 유지된다**: 같은 환자의 section끼리는 독립이 아니므로 결과의 일반성은 환자 수에 달려 있는데, 두 section을 빼도 환자 8명은 그대로다(P11은 T1·T2로 유지, LUSC 3명 구성 유지).
- **남기는 쪽이 더 편향된다**: 남은 spot은 조직 가장자리만 대표하므로, 포함하면 P11의 세포 구성이 가장자리 쪽으로 치우친다.
- **컷오프를 낮추지 않은 이유**: 이 두 section만 기준을 낮추면 RNA 회수에 실패한 저품질 spot을 다시 들이게 된다.

![P11_T3, P11_T4 QC spatial](docs/figures/phase3_01_P11_T3_T4_qc_spatial.png)

최종 **18 sections / 39,299 spots / 13,858 genes**(섹션별 min_cells = 3 필터 후 공통 유전자). C1QC, SPP1, ISG15, CD68, CSF1R 등 TAM marker는 모두 최종 유전자 목록에 포함되었다. 상세 과정은 `phase3_project/01_preprocessing.ipynb` 참고.

## Phase 3b. cell2location 학습 및 Spatial Mapping
Phase 3a-1의 reference와 3a-2의 Visium 데이터를 입력으로 사용하였다. 학습은 GPU가 필요하여 Google Colab에서 실행하였다(`Step A - reference_ML (Regression Model).ipynb`, `Step B - cell2location_spatial_mapping (Cell2location Model).ipynb`).

cell type별 발현 signature는 cell2location의 `RegressionModel`(Negative Binomial regression)로 추정하였다. 단순 평균 대신 NB regression을 사용하는 이유는 scRNA-seq count의 과분산을 다루면서 library 간 기술적 차이를 공변량(`batch_key = library`)으로 보정한 cell type별 기대 발현량을 얻기 위해서다.

**Step A. Reference signature (RegressionModel)**
- 입력: reference 40,954 cells / 20 cell types, `filter_genes`(공식 튜토리얼 권장값) 후 15,022 genes
- 설정: `labels_key = ref_label`, `batch_key = library`
- 학습: 250 epochs, `seed = 42`
- 출력: signature 행렬 15,022 genes × 20 cell types

**Step B. Spatial mapping (Cell2location)**
- 입력: Visium 39,299 spots, reference signature와 공통 유전자 **11,566개**
- 설정: `batch_key = section_id`, `N_cells_per_location = 30`, `detection_alpha = 20`
- 학습: 30,000 epochs, `seed = 42`
- 출력: spot × cell type abundance. 이후 분석에는 posterior의 5% 분위수(q05), 즉 "최소한 이만큼은 있다"고 높은 확신을 가질 수 있는 값을 사용한다.

| 하이퍼파라미터 | 값 | 근거 / 한계 |
|---|---|---|
| `N_cells_per_location` | 30 | 튜토리얼 값. 튜토리얼은 조직 이미지에서 핵을 세어 조정하길 권장하나, 이 데이터의 H&E로 세포 수를 추정하지 않았다. |
| `detection_alpha` | 20 | 섹션 간 RNA 검출 효율 차이가 큰 데이터에 권장되는 현재 튜토리얼 기본값. 18개 section의 median UMI가 섹션마다 크게 달라 적합하다고 판단했다. 튜토리얼은 20과 200을 모두 시험하길 권장하나 20만 수행하였다. |

![Step B 학습 곡선 (ELBO)](docs/figures/phase3_stepB_learning_plot_history.png)

## Phase 3c. TAM 공간 분포와 공존 분석
cell2location이 추정한 spot별 q05 abundance로 세 TAM program의 조직 내 분포가 서로 다른지, 각 TAM program이 어떤 cell type과 같은 spot에 공존하는지 분석한다. 이를 통해 Phase 2c의 sample 단위 관찰이 spot 단위 공존으로도 나타나는지 확인한다.

**Deconvolution sanity check**
시각화 설정을 정하기 위해 한 section(P24_T1)을 먼저 그렸을 때 TAM abundance가 예상보다 매우 낮게 보였다. cell2location 결과에는 정답이 없으므로, 모델 문제인지 실제 분포인지를 39,299 spot 전체에서 확인하였다.

- **전체 abundance**: spot당 추정 세포 수 median 15.8로, q05가 posterior 하위 5% 값임을 고려하면 prior(30) 대비 정상 범위였다.
- **공간/reference 비율 (= Visium 비중 ÷ scRNA-seq 비중)**: 비면역 세포는 1보다 크고 면역 세포는 대부분 1보다 작았다. 조직을 해리하는 과정에서 면역세포가 scRNA-seq에 과대표집되면(Denisenko et al., 2020) 분모가 커져 비율이 1보다 작아지므로, 이와 일치하는 정상 패턴이다(예: T cell은 Visium 3.6% ÷ scRNA-seq 34.6% ≈ 0.10).
- **ISG15 오귀속 여부**: TAM 중 ISG15만 비율이 1을 넘어, 다른 세포의 IFN 신호가 잘못 귀속됐는지 확인하였다. ISG15 상위 spot에는 macrophage marker가 3–6배 높았고 Malignant와는 음의 상관(ρ = −0.34)이어서 오귀속은 기각되었다.
- **TAM 간 높은 공간 상관**: TAM 3종의 spot 간 상관이 모두 높았다(ρ = 0.73–0.81). macrophage가 많은 spot에 셋이 함께 많아서일 수도, signature가 너무 비슷해 모델이 구분하지 못해서일 수도 있다. 공통 발현 유전자의 영향을 제거(centering)한 signature 유사도는 TAM끼리 0.78–0.82였고, 가장 덜 비슷한 ISG15–SPP1 쌍의 공간 상관이 오히려 가장 높았다. 따라서 모델 혼동보다 macrophage 밀도라는 공통 요인 쪽에 무게가 실린다(signature 유사도는 전체 15,022개 유전자 기준이며, 실제 mapping에 쓰인 11,566개로는 재계산하지 않았다).
- **ISG15 TAM의 구분 정도**: reference에서 ISG15 TAM을 다른 TAM과 가르는 유전자는 1형 ISG보다 IFN-γ 연관 모듈(CXCL9/10/11, GBP1, STAT1)이었다. Visium에서 ISG15 몫은 이 모듈 발현과 약한 양의 상관을 보였다(ρ ≈ 0.28, macrophage 밀도 컷에 강건). 같은 발현을 입력으로 한 추정값과의 비교라 독립 검증은 아니며, 이 조건에서도 상관이 약하다는 것은 모델의 ISG15 구분력이 제한적임을 뜻한다.  

모델은 정상적으로 작동했으며, 낮아 보인 주원인은 섹션별 최댓값으로 정해진 색 스케일이었다. 이후 vmax를 전체 spot 기준 99.2 percentile로 고정하였다(cell2location 튜토리얼 기준).  

**해석 규칙**
- ISG15 TAM은 다른 TAM과 부분적으로만 구분되므로 순수한 subtype 위치로 서술하지 않는다.
- TAM 간 공간 관계는 macrophage 밀도의 영향을 받으므로, macrophage 총량을 통제한 부분상관으로 본다(아래 정량 분석).

**한계 및 후속 처리**
- C1QC:ISG15 비율이 reference(약 10:1)와 달리 공간에서는 약 1:1로 나타났다. 해리 편향만으로는 설명되지 않으며, 원인은 확정하지 못했다.
- spot당 추정 세포 수가 물리적으로 불가능한 수준(최대 422)인 spot이 일부 section에 몰려 있었다. 이 spot들을 제외해도 SPP1~ISG15 공존과 SPP1의 상대적 종양 근접(H4)은 8/8명에서 유지되었다(노트북 Appendix A2. H3는 이 검사에 포함하지 않았다).

**TAM 공간 분포와 조직 맥락**
18개 section에서 TAM 3종과 주요 세포(Malignant, Fibroblast, Endothelial, T·B cell)의 분포를 지도로 그려 가설을 세우고(정성), 각 가설을 section 내 부분 Spearman 상관 → 환자별 중앙값으로 8명 전체에서 판정하였다(정량). 부분상관은 spot의 세포 밀도 공통 요인을 통제하기 위해 사용하였다(TAM 간: macrophage marker 발현, TAM–조직: log UMI).

| 가설 | 지도 관찰 | 정량 결과 (8명) | 판정 |
|---|---|---|---|
| H3 ISG15 TAM은 T cell과 함께 위치 | P19, P17 등에서 겹침 | ISG15~T 0.56 (8/8 양수) vs C1QC 0.37, SPP1 0.39. 환자별로는 SPP1보다 8/8명, C1QC보다 6/8명에서 높음 | **지지** |
| H4 SPP1은 종양 쪽, C1QC는 종양 밖 | P16, P11에서 뚜렷 | TAM 3종 모두 중앙값은 음수(종양을 피함, SPP1은 6/8명)이나, SPP1~Malignant > C1QC~Malignant 8/8 (부호 검정 p ≈ 0.008) | **수정 지지**: SPP1이 상대적으로 가장 가깝다 |
| H5 C1QC 분리는 종양 경계가 있는 section에서만 | P11, P16에서 C1QC가 다른 TAM과 분리 | 경계 있는 P11, P16에서만 SPP1~Malignant 양수(+0.46, +0.22) | **가설 수준** (해당 환자 2명) |
| H1 ISG15 TAM은 기질 구역에 위치 | P10, P19에서 부분 겹침 | Fibroblast와 TAM 3종 모두 양수(ISG15 0.77, C1QC 0.67, SPP1 0.60) | ISG15 특이성 약함 → **TAM 공통 특성** |
| H2 C1QC는 림프 응집(B cell) 쪽 | 겹치지 않음 | 3종 모두 약함(0.16–0.23) | **기각** |

추가로, macrophage 밀도를 통제해도 SPP1~ISG15는 8명 전원에서 같은 spot에 함께 많았다.

![H4: SPP1 / C1QC / Malignant (P16_T1)](docs/figures/phase3_03_overlay_H4_SPP1_tumor_P16_T1.png)
![H3: ISG15 / C1QC / T cell (P19_T1)](docs/figures/phase3_03_overlay_H3_ISG15_Tcell_P19_T1.png)
![TAM × 조직 맥락 부분상관 (8명 중앙값)](docs/figures/phase3_03_tam_context_partial_spearman_heatmap.png)

**Phase 2c와의 연결**: Phase 2c의 sample 단위 연관(ISG15 TAM × T, r = 0.835)이 spot 단위에서도 나타났다. ISG15 TAM을 다른 TAM과 가르는 IFN-γ 모듈(CXCL9/10)이 T cell 모집 chemokine이라는 점과도 같은 방향이다.

**견고성**: 물리적으로 불가능한 세포 수가 추정된 spot을 제외해도 SPP1~ISG15 공존과 H4는 유지되었고(Appendix A2), ISG15 비중이 높은 spot이 저품질 spot에 몰려 있지 않았다(A1). 18개 section 지도 전체(`results/figures/`)와 상세 과정은 `phase3_project/03_niche_analysis.ipynb` 참고.

> **한계**
> - spot(55 µm) 안의 공존이며, 이웃 spot 간 근접·세포 간 상호작용·인과는 알 수 없다.
> - 지도 판정은 육안 기반이며, 정량 판정의 독립 단위는 환자 8명이다.

---

# Phase 4. Complement and IFN

C1q는 죽은 세포를 염증 없이 치우는 항상성 분자이고 IFN은 면역을 켜는 신호이다. 그런데 TAM에서는 C1q 프로그램(C1QC TAM)과 IFN 프로그램(ISG15 TAM)이 모두 종양 편에 서는 것으로 보고된다. 면역을 정리하거나 켜는 분자가 왜 TAM에서 함께 종양 편에 서는가?
앞 Phase에서 두 프로그램이 완전히 분리된 집단이 아닐 수 있다는 단서가 있었다. ISG15 TAM 261개 중 137개(52%)는 저자 라벨이 tMac3·tMac8이었고, 이 두 라벨의 세포는 본 분석에서 대부분 C1QC TAM으로 분류되었으며(각각 61%, 80%; Phase 2a), 공간에서도 C1QC TAM과 부분적으로만 분리되었다(Phase 3). Phase 2c가 샘플 단위, Phase 3이 spot 단위로 TAM을 봤다면, Phase 4는 세포 하나 단위로 내려가 같은 TAM 안에서 두 프로그램의 관계를 본다.  

**가설 (결과 확인 전 작성)**
- H1: TAM 내부에서 C1q 프로그램과 IFN-I 프로그램은 음의 상관을 보인다.
  - C1q는 1형 IFN 생산을 억제할 수 있다 (Lood 2009; Son 2015).
  - 단, 근거는 pDC의 IFN *생산* 억제이고 본 분석은 TAM의 IFN *반응*을 측정하므로 간접 예측이다.
- H2 (탐색적): C1q 프로그램과 IFN-II 프로그램의 관계는 방향을 사전에 예측하지 않는다.
  - C1q가 CD8⁺ T 세포의 IFN-γ를 증가시킨다는 보고(Eddens 2024)와 억제한다는 보고(Ling 2018)가 공존하며, 둘 다 감염·자가면역 모델이다.

## Phase 4a-1. gene set definition (C1q, IFN-I, IFN-II)

결과를 보기 전에 검출 기준과 세트 구성 규칙을 먼저 정했고, 정의 과정에서 발견한 문제에 따라 설계를 바꿨다.  

| 결정 | 근거 | 결과 |
|---|---|---|
| 검출 기준 | 대조군 유전자로 배경 수준 측정 (TAM 내 CD3E 최대 0.8%, T cell 내 CD3E 12.6%) | 0.8% 이하 제외 / 12.6% 이상 주 세트 |
| C1q 세트 | 고전경로 유전자 중 C4는 미검출, C1R·C1S는 검출이 약하고 Hallmark IFN 세트에 포함, C2는 검출 통과했으나 사람 단핵구에서 IFN-γ·IFN-α로 유도됨 (Strunk 1985; Lappin 1990) | C1QA/B/C만 사용, C2는 민감도 |
| 검출 판정 단위 | TAM 합친 기준은 ISG15 TAM(약 5%) 프로그램을 희석 (CXCL9: ISG15 TAM 54.6%, 합친 기준으로는 주 세트 미달) | subtype별 판정 (한 subtype이라도 통과하면 포함) |
| IFN 1형/2형 분리 | Hallmark 차집합 결과 IFIT1은 2형 전용, ISG15·MX1은 공통으로 분류 → 생물학과 불일치 | 원 세트 + 부분상관으로 변경, 차집합은 민감도 |

## Phase 4a-2. program scoring

4a-1에서 정한 세트로 TAM 세포마다 점수를 매기고, 점수를 03에서 믿고 써도 되는지 확인했다.  

**입력**
- Phase 2 TAM 객체(`MAC_DEG_H5AD`, log1p, raw 41,861 genes), C1QC / SPP1 / ISG15-associated TAM만 사용
- blood 샘플의 TAM 2개 제외, p2 제외(TAM 샘플당 8~9개) → 환자 6명(p1, p3–p7), 3,612 cells

**점수화**: `sc.tl.score_genes` (Tirosh 2016), `use_raw=True`, `random_state=42`

| 점수 | 세트 | 유전자 수 |
|---|---|---|
| `score_C1q` | C1QA/B/C | 3 |
| `score_IFNa` | Hallmark IFN-α (주 세트) | 65 |
| `score_IFNg` | Hallmark IFN-γ (주 세트) | 140 |
| `score_IFN` | IFN-α ∪ IFN-γ (한 축) | 152 |

**점수 확인**

| 확인 | 결과 | 03에 미친 영향 |
|---|---|---|
| 범위 제한 (subtype 안 퍼짐, IQR) | C1q: C1QC 1.13, SPP1 **2.10**, ISG15 1.29 / IFN은 ISG15가 가장 넓음 | C1QC·ISG15는 C1q가 좁게 몰려 상관이 약하게 나올 수 있음. IFN 쪽은 포화 없음 |
| depth (점수 ~ total_counts) | C1q \|ρ\| < 0.1 / IFN-α 최대 0.21 / IFN-γ 0.30~0.48 | 발현 낮은 유전자가 많은 IFN-γ 세트가 depth를 따라감 → 03에서 depth를 부분상관으로 항상 통제 |
| IFN-α ~ IFN-γ 겹침 (depth 통제 부분상관, 기준 \|ρ\| > 0.7) | C1QC 0.618 / SPP1 0.740 / ISG15 0.780 | C1QC만 1형/2형 분리. SPP1·ISG15는 IFN 한 축으로 분석 |
| 칸별 세포 수 | 최소 24 cells (ISG15 p3) | 최소 세포 수 기준 없이, 신뢰구간 표시 + 세포 수 가중으로 처리 |

`score_IFN`은 152개 중 140개가 IFN-γ 세트라, SPP1·ISG15의 IFN 한 축 결과는 사실상 IFN-γ 성분 위주의 관계다.

상세: `phase4_complement_ifn/02_program_scoring.ipynb`

## Phase 4b. within-subtype correlation

subtype × 환자 칸 안에서 C1q와 IFN의 Spearman 부분상관을 구하고, 환자를 1개 단위로 모아 검정했다.

**설계 (결과 확인 전 작성)**
- 통제: depth는 항상, C1QC는 다른 IFN 축도 통제
- 환자 단위 요약: 환자별 ρ 6개의 중앙값, 양수/음수 환자 수
- 검정: Wilcoxon 부호순위, 4개 검정 BH 보정 (기준 BH p < 0.05). 환자 6명이라 6명 전원이 같은 방향이어야 유의 가능

**주 분석**

| 분석 | subtype | 중앙값 ρ | 양수 환자 | p_BH | Fisher z 합산 ρ [95% 신뢰구간] |
|---|---|---|---|---|---|
| H1: C1q ~ IFN-α \| IFN-γ | C1QC | +0.111 | 4/6 | 0.875 | +0.052 [−0.052, 0.155] |
| H2: C1q ~ IFN-γ \| IFN-α | C1QC | +0.001 | 3/6 | 0.917 | −0.006 [−0.050, 0.038] |
| C1q ~ IFN (한 축) | SPP1 | +0.140 | 4/6 | 0.625 | +0.132 [0.058, 0.204] |
| C1q ~ IFN (한 축) | ISG15 | −0.060 | 2/6 | 1.000 | −0.042 [−0.168, 0.085] |

4개 검정 모두 유의한 상관이 관찰되지 않았다(상관이 없다는 뜻은 아니다. 아래 한계의 검출력 참고). H1은 예측(음의 상관)과 반대 방향이었으나 유의하지 않았다.

![C1QC TAM H1 / H2](docs/figures/phase4_subtype_c1qc_h1h2.png)
*H1은 세포가 많은 환자들 사이에서 방향이 갈린다(p3 음, p1·p7 양). H2는 모든 환자가 0을 걸친다.*

**민감도 분석** (판정 규칙: 부호와 유의 여부가 주 분석과 같으면 유지, 한 민감도에서만 다르면 주의, 같은 분석이 민감도 과반에서 유의하면 재검토)

| 분석 | Fisher z (세포 수 가중) | C1q+C2 | calling marker 제거 | B 규칙 | UCell | 차집합 | 크기 맞춤 (1,000회) | 종합 |
|---|---|---|---|---|---|---|---|---|
| H1 | 유지 | 유지 | 유지 | 유지 | 유지 | 유지 | 유지 (부호 100%, 유의 0%) | 유지 |
| H2 | 주의 (부호) | 주의 (부호) | 유지 (6/6 양수) | 유지 | 유지 | 유지 (6/6 양수) | 유지 (유의 0%) | 유지 (부호 변경은 0 근처) |
| SPP1 | **유의** (ρ 0.132, p_BH 0.002) | 유지 | 유지 (6/6 양수) | 유지 | 유지 (6/6 양수) | — | — | 주의 |
| ISG15 | 유지 | 유지 | 유지 | 유지 | 유지 | — | — | 유지 |

유의한 경우는 SPP1 Fisher z 1개뿐이라 재검토에 해당하지 않는다.

**subtype 간 패턴 (IFN 한 축)**

| subtype | 중앙값 ρ | Fisher z (RE) | 95% 신뢰구간 |
|---|---|---|---|
| C1QC | +0.037 | +0.048 | −0.020 ~ 0.115 |
| SPP1 | +0.140 | +0.132 | 0.058 ~ 0.204 |
| ISG15 | −0.060 | −0.042 | −0.168 ~ 0.085 |

ISG15만 음의 방향이지만 세 subtype의 신뢰구간이 모두 겹친다. 미리 정한 규칙에 따라 ISG15가 다르다고 말하지 않는다. SPP1(C1q 퍼짐이 가장 넓음) > C1QC(C1q가 좁게 몰림)는 범위 제한 예상과 일관된다.  

![subtype 간 패턴: C1q ~ IFN (한 축)](docs/figures/phase4_subtype_1axis.png)
*환자별 ρ(점, 크기 = 세포 수)와 95% 신뢰구간(가로선), 맨 아래 마름모는 Fisher z(RE)로 합친 값. 세로선은 0.*

**결론**
- 이 데이터(환자 6명, inDrop)로는 같은 TAM 안에서 C1q와 IFN 프로그램 사이의 유의하고 일관된 상관이 관찰되지 않았다(SPP1만 Fisher z 합산 신뢰구간이 0을 걸치지 않으나, 환자 단위 주 분석에서는 유의하지 않았다). H1(음의 상관)은 지지되지 않았다.
- 두 가지 관찰이 남았다.
  - **SPP1의 양의 경향**: 주 분석·모든 민감도에서 양의 방향을 유지했고, 세포 수 가중 시 0을 걸치지 않았다. SPP1은 범위 제한이 가장 적은 subtype이다. SPP1 TAM 안에서 C1q가 높은 세포일수록 IFN 반응도 높다는 것은, SPP1 TAM 안에 C1QC·ISG15 쪽 상태에 가까운 세포가 섞여 있을 가능성과 일관된다. 다만 4c에서 이 경향이 세포 구성에 민감한 것이 확인되어, 더 큰 코호트에서 재현이 필요하다.
  - **H1의 환자 간 방향 차이**: 세포가 많은 환자들은 신뢰구간이 좁은데도 방향이 갈렸다(p3 확실한 음, p1·p7 확실한 양). H1이 0이 된 것은 불확실성보다 환자 간 차이 때문이다.

### 한계
- **검출력**: 환자 6명 Wilcoxon의 최소 p는 0.031이며, 4개 검정 BH에서 하나가 유의하려면 최소 3개 검정이 동시에 6명 전원 같은 방향이어야 한다(1개만 그러면 보정 p = 0.125). 따라서 유의한 결과가 없다는 것은 효과가 없다는 뜻이 아니라 이 설계로 검출하기 어려웠다는 뜻으로 함께 해석해야 하며, subtype 간 차이를 가려낼 힘도 부족하다.
- 상관은 인과도 순서도 아니다. mRNA는 단백질 양이나 보체 활성 자체가 아니다.
- ISG15 TAM의 음의 부호는 정규화의 영향일 수 있다. CP10K는 세포마다 총합을 고정하므로, IFN 유전자 발현이 크게 오른 세포에서는 C1q의 상대값이 실제 변화 없이도 낮아질 수 있다. depth 통제만으로는 이 영향이 제거되지 않는다.
- SPP1·ISG15는 IFN-α·IFN-γ가 분리되지 않아 1형/2형을 구분한 해석이 불가능하며, 한 축 점수는 IFN-γ 성분 위주다.
- inDrop의 낮은 UMI로 IFN-γ 점수가 depth를 따라간다 (부분상관으로 통제).
- 외부 IFN 세트(Hallmark)와 C2 판정 근거는 in vitro 자극 실험 기반이다. Interferome은 점검 중으로 사용하지 못했다.
- SPP1 양의 경향은 세포 구성에 민감하다. doublet 점수 상위 세포를 제외하면 중앙값이 0.140 → 0.053으로 줄어든다(4c). doublet으로 설명된다는 근거는 찾지 못했으나(점수 통제 시 0.123 유지, 제외된 세포 자체의 상관이 더 낮음), 경향이 견고하다고 보기는 어렵다.

### 다음 질문
- SPP1 TAM은 독립된 집단인가, 여러 상태가 섞인 연속체인가?
- H1의 환자 간 방향 차이는 무엇(미세환경, 병기 등)에 따라 갈리는가? 더 많은 환자가 있는 코호트에서 재현되는가?
- C1q가 높은 TAM과 IFN 반응이 높은 TAM은 공간적으로 어디에 있는가? (Phase 3 Visium)
  - 단, Visium spot에는 여러 세포가 섞여 있어 spot 수준의 두 프로그램 상관은 "같은 세포에서 켜지는가"를 답하지 못한다. Phase 4가 샘플 → spot → 세포로 층위를 좁혀온 흐름과도 어긋나므로, 세포 수준 해상도를 가진 공간 데이터(Xenium, CosMx 등)가 필요하다고 보고 이번 Phase에서는 수행하지 않았다.
- ISG15 TAM의 IFN 반응은 면역자극 쪽인가 저항 쪽인가? (Benci 2019의 IFNG.GS vs ISG.RS — 261 cells로는 더 쪼개기 어려워 향후 과제로 둔다)

## Phase 4c. doublet 민감도

4b에서 유일하게 방향이 일관됐던 SPP1의 양의 경향이 doublet 때문인지 확인했다. SPP1은 종양세포도 발현하므로 대식세포+종양세포 doublet이 SPP1 TAM으로 분류됐을 수 있고, doublet은 유전자가 전반적으로 많이 검출되어 C1q·IFN 점수를 함께 끌어올릴 수 있다.

전체 44,860 cells에 Scrublet 점수를 계산해(제거 없이) TAM에 붙인 뒤, 제외와 통제 두 방식으로 4b를 다시 돌렸다.

| 확인 | 결과 |
|---|---|
| subtype별 doublet 점수 중앙값 | C1QC 0.049 < ISG15 0.061 < SPP1 0.062 (예상과 일관, 예측 비율은 모두 0.4% 미만) |
| 점수 상위 제외 (5 / 10 / 20%) | SPP1만 단조 감소 0.140 → 0.118 → 0.077 → 0.053. H1은 0.109~0.119로 불변 |
| doublet 점수를 통제 변수로 (세포 유지) | SPP1 0.123으로 유지 (p_BH 0.417) |
| 제외된 세포 vs 남은 세포 | 상위 20% 세포 0.189 (n=364) < 나머지 0.288 (n=981), 환자 섞은 참고 수치 |

어느 방식에서도 BH 보정 후 유의한 결과는 없어 4b 결론은 유지된다. SPP1 양의 경향이 doublet으로 설명된다는 근거는 찾지 못했다(세포를 빼면 줄지만, doublet 점수를 통제하면 유지되고 제외된 세포 자체의 상관이 더 낮다). 다만 세포 제외 방식에서 중앙값이 1/3로 줄어드는 만큼, 이 경향은 세포 구성에 민감하다.  

> **한계**
> - inDrop 저UMI로 doublet 점수가 눌려(예측 비율 0.41%) Scrublet 예측 기준은 사실상 작동하지 않았다. 점수 상위 백분위 컷도 doublet만이 아니라 검출 유전자 수 등 다른 성질을 함께 반영할 수 있다.
> - 4b의 다른 민감도와 달리 판정 규칙을 결과 확인 전에 확정하지 않았다. 위 해석은 여러 방식의 결과를 함께 본 사후 판단이다.

상세: `phase4_complement_ifn/04_doublet_sensitivity.ipynb`

---

# Limitations
- **독립 단위의 수**: 분석의 독립 단위는 환자다. scRNA-seq은 tumor 환자 7명(상관 분석·Phase 4는 6명), Visium은 8명으로, sample·section·spot·세포 수가 많아도 일반화는 환자 수에 제한된다. leave-one-patient-out으로 단일 환자 의존성은 확인했으나 이 한계 자체를 해결하지는 못한다.
- **비율 데이터(compositional)**: 세포 비율은 합이 1이므로 한 세포가 늘면 다른 세포가 자동으로 줄어든다. 비율 간 상관(Phase 2c)과 공간 비율 비교(Phase 3)는 이 구조적 의존성의 영향을 받는다(Aitchison, 1986). Phase 2a-3의 broad 비율은 분모에 Unresolved(종양·상피 포함)가 들어가 종양세포가 많은 sample의 면역세포 비율이 낮게 보일 수 있다. Phase 2c는 면역세포만 분모로 써서 이 부분을 줄였고, Phase 3은 macrophage 밀도·log UMI를 통제한 부분상관으로 공통 요인을 줄였으나, 합이 1이라는 제약 자체는 남는다.
- **세포 단위 통계**: DEG의 p값은 세포를 독립 관측으로 취급하므로 환자 간 재현성을 뜻하지 않는다(Squair et al., 2021).
- **deconvolution에는 정답이 없다**: cell2location 결과는 추정치이며, 정확도 대신 생물학적 일관성과 sanity check로 평가하였다. ISG15 TAM은 공간에서 다른 TAM과 부분적으로만 구분된다.
- **공존 ≠ 상호작용**: spot(55 µm) 안의 공존이나 세포 안의 프로그램 상관은 세포 간 접촉, 조절 관계, 인과를 뜻하지 않는다.
- **사후 분석**: ISG15–SPP1 log-ratio 등 일부 분석은 결과 확인 후 설계되었으므로 탐색적으로 해석한다.
- **향후 과제**: NMF 기반 niche 분해, 모듈 유전자를 제외한 cell2location 재학습(ISG15 TAM 독립 검증), 독립 코호트에서의 재현.

---

# Data

| 소스 | 데이터셋 | 내용 | Phase |
|------|----------|------|-------|
| GEO (NCBI) | GSE127465 | 폐암 tumor/blood scRNA-seq (Zilionis 2019, inDrop) | Phase 1, 2a, 2c, 3a-1, 4 |
| GEO (NCBI) | GSE154763 | 8개 암종 myeloid pan-cancer atlas (Cheng 2021) | Phase 2b |
| ArrayExpress (EBI) | E-MTAB-13530 | NSCLC Visium (De Zuani 2024); 40 sections 중 tumor 20 sections 사용 → QC 후 18 | Phase 3 |
| MSigDB | Hallmark gene sets (v2026.2.Hs) | IFN-α / IFN-γ response 세트 | Phase 4 |

## GSE127465 다운로드 방법
1. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127465 접속
2. `GSE127465_RAW.tar` 다운로드
3. 압축을 풀어 `dataset/raw/GSE127465_RAW/`에 위치

## GSE154763 다운로드 방법
1. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154763 접속
2. ESCA, KIDNEY, LYM, MYE, OV-FTC, PAAD, THCA, UCEC 각각의 metadata + normalized_expression 쌍 다운로드
3. `dataset/phase2b/`에 위치

## E-MTAB-13530 다운로드 방법
1. https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13530 접속 (GEO 아님 — EBI ArrayExpress/BioStudies)
2. 섹션별 Space Ranger output(`filtered_feature_bc_matrix.h5` + `spatial.tar`) 다운로드. raw FASTQ는 불필요
3. `dataset/phase3/raw/<section_id>/`에 위치

## MSigDB Hallmark 다운로드 방법
1. https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp 접속
2. H: hallmark gene sets (`h.all.v2026.2.Hs.symbols.gmt`) 다운로드
3. `dataset/phase4/`에 위치

## Processed Data

중간/최종 처리 결과물(h5ad)은 용량 문제로 GitHub에 포함되지 않는다. (Google Drive 링크: 추후 추가)

| 파일 | 내용 | Phase |
|------|------|-------|
| `GSE127465_mac_phase2a_deg.h5ad` | Phase 2 최종 TAM annotation (`tam_subtype_final`) — Phase 3·4 입력 | Phase 2a |
| `phase3_reference_GSE127465.h5ad` | cell2location reference (40,954 cells / 20 types) | Phase 3a-1 |
| `E-MTAB-13530_tumor_final_merged.h5ad` | Visium tumor 18 sections 병합 (39,299 spots) | Phase 3a-2 |
| `E-MTAB-13530_mapped_fin.h5ad` | cell2location q05 abundance 매핑 결과 | Phase 3b |

나머지 중간 산출물은 노트북을 순서대로 실행하면 재현 가능하다.

---

# How to Reproduce

| 순서 | 노트북 | 환경 |
|---|---|---|
| 1 | `phase1_scrna/01_geo_pipeline.ipynb` → `02_macrophage_input_construction.ipynb` | spatial |
| 2 | `phase2_analysis/01_tam_subset.ipynb` → `02_DEG_analysis.ipynb` → `03_TME_composition.ipynb` → `04_pancancer_TAM_validation.ipynb` → `05_immune_ecosystem.ipynb` | spatial |
| 3 | `phase3_project/00_reference_construction.ipynb` → `01_preprocessing.ipynb` | spatial |
| 4 | `phase3_project/02_cell2location_deconvolution.ipynb` (유전자 필터 확인) | cell2loc |
| 5 | `Step A - reference_ML (Regression Model).ipynb` → `Step B - cell2location_spatial_mapping (Cell2location Model).ipynb` | Google Colab (GPU) |
| 6 | `phase3_project/03_niche_analysis.ipynb` (`03b_overlay_cell2location.ipynb`는 cell2loc 환경에서 겹침 지도 생성) | spatial |
| 7 | `phase4_complement_ifn/01_gene_set_definition.ipynb` → `02_program_scoring.ipynb` → `03_within_subtype_correlation.ipynb` → `04_doublet_sensitivity.ipynb` | spatial |

---

# Environment

## 기본 분석 환경 (Phase 1–4)
```bash
conda env create -f environment.yml
conda activate spatial
```

## cell2location 환경 (Phase 3b)
scvi-tools/torch가 scanpy·numpy 버전을 강하게 제약하므로 기본 환경과 분리하였다.

- **로컬** (`02_cell2location_deconvolution.ipynb`, `03b_overlay_cell2location.ipynb`)
  ```bash
  conda env create -f environment_cell2loc.yml
  conda activate cell2loc
  pip install torch --index-url https://download.pytorch.org/whl/cu121
  pip install cell2location==0.1.5 pyro-ppl==1.9.1
  python -m ipykernel install --user --name cell2loc --display-name "Python (cell2loc)"
  ```
- **학습** (Step A·B): 로컬 GPU(RTX 4060 8GB VRAM) 한계로 Google Colab에서 실행하였다. `pip install cell2location==0.1.5 pyro-ppl==1.9.1` (scvi-tools 1.5.1이 함께 설치됨).

패키지 상세 내역: [docs/environment.md](docs/environment.md)

## 재현성
- PCA, UMAP, Leiden, `score_genes`, permutation, cell2location 학습에 `random_state` / `seed = 42`를 지정하였다.
- Windows 환경에서 재현성을 확인하였으며, OS 및 패키지 버전 차이에 따라 결과가 일부 달라질 수 있다. 동일 환경 내 재실행 시 결과가 일관적으로 재현되는지를 기준으로 삼았다.
- Colab 환경은 시간에 따라 기본 패키지 버전이 바뀔 수 있으므로, 위에 기록한 cell2location·pyro-ppl·scvi-tools 버전을 기준으로 한다.

---

# Tech Stack

- **scRNA-seq**: Scanpy, AnnData, harmonypy, Scrublet(Scanpy 내장), leidenalg
- **Spatial**: cell2location (scvi-tools, Pyro), Squidpy
- **통계·점수화**: SciPy, statsmodels, scikit-learn(kNN label transfer), pyUCell
- **시각화**: matplotlib, seaborn, upsetplot
- **실행 환경**: Jupyter Notebook, Google Colab (GPU)

---

# Project Structure

```
scRNA-seq-Cancer-Immunology-Analysis/
├── README.md
├── environment.yml                         ← 기본 분석 환경 (spatial)
├── environment_cell2loc.yml                ← cell2location 환경
├── docs/
│   ├── environment.md
│   ├── figures/                            ← README에 사용되는 figure
│   │   └── bak/                            ← 이전 버전 figure
│   ├── refer/                              ← 참조 논문 supplementary (Table S3, Figure 5B marker 등)
│   └── results/                            ← signature overlap(hypergeometric) 등 결과 csv
├── dataset/                                ← GitHub 미포함 (raw, phase1–4 중간 산출물)
├── models/                                 ← 학습된 cell2location 모델 (GitHub 미포함)
├── results/
│   └── figures/                            ← Phase 3 section별 지도 (3_5 TAM, 3_6 조직 맥락, 3_7 겹침)
├── utils/
│   ├── paths.py                            ← 경로 관리
│   ├── params.py                           ← 공통 파라미터 (random_state 등)
│   ├── common.py                           ← 표 강조 등 공통 helper
│   ├── report.py                           ← AnnData 상태 출력
│   └── sample_proportion_cal.py            ← sample별 조성 계산
├── phase0_basics/
│   └── 01_pbmc_tutorial.ipynb              ← Scanpy 기초 실습
├── phase1_scrna/
│   ├── 01_geo_pipeline.ipynb               ← QC~Leiden + broad cell-type annotation
│   ├── 02_macrophage_input_construction.ipynb  ← Figure 5B 기반 Mo/Mø/DC 재정제 → Mac_like
│   ├── 03_qc_threshold_validation.ipynb    ← QC 임계값 검증
│   ├── 03_troubleshooting_log.ipynb
│   └── 04_troubleshooting_log.ipynb
├── phase2_analysis/
│   ├── 01_tam_subset.ipynb                 ← Mac_like 재클러스터링 + 초기 annotation (2a-1)
│   ├── 02_DEG_analysis.ipynb               ← DEG-A/B, hypergeometric, 저자 라벨 대조 (2a-2)
│   ├── 03_TME_composition.ipynb            ← sample별 TAM / TME 조성 (2a-3)
│   ├── 04_pancancer_TAM_validation.ipynb   ← pan-cancer 분포 + 폐암 signature 재현 (2b)
│   ├── 05_immune_ecosystem.ipynb           ← immune ecosystem 상관, LOPO, log-ratio (2c)
│   └── 06_troubleshooting_log.ipynb
├── phase3_project/
│   ├── 00_reference_construction.ipynb     ← tumor-only reference 구축 (3a-1)
│   ├── 01_preprocessing.ipynb              ← Visium QC·병합 (3a-2)
│   ├── 02_cell2location_deconvolution.ipynb    ← 유전자 필터 + 학습 요약 (3b)
│   ├── Step A - reference_ML (Regression Model).ipynb          ← Colab: signature 학습
│   ├── Step B - cell2location_spatial_mapping (Cell2location Model).ipynb  ← Colab: spatial mapping
│   ├── 03_niche_analysis.ipynb             ← sanity check, 공간 분포·공존 분석 (3c)
│   ├── 03b_overlay_cell2location.ipynb     ← 겹침 지도 생성 (cell2loc 환경)
│   ├── 04_troubleshooting_log.ipynb
│   └── src/
│       ├── preprocess.py                   ← Visium 로드·QC·병합
│       └── scRNA_prepro.py                 ← reference scRNA-seq 전처리
└── phase4_complement_ifn/
    ├── 01_gene_set_definition.ipynb        ← C1q / IFN gene set 정의 (4a)
    ├── 02_program_scoring.ipynb            ← 점수화, depth·분리 가능성 확인 (4a)
    └── 03_within_subtype_correlation.ipynb ← subtype 내 C1q ~ IFN 상관, 민감도 (4b)
```

---

# References

## Data & anchor studies
- Zilionis R, Engblom C, Pfirschke C, et al. Single-cell transcriptomics of human and mouse lung cancers reveals conserved myeloid populations across individuals and species. *Immunity*. 2019;50(5):1317–1334. (GSE127465)
  - Phase 1 broad annotation: Figure 1E lineage marker / Mo/Mø/DC 재정제: Figure 5B reference state score
  - Phase 2a 저자 라벨 대조, Phase 3 비면역 라벨 복원: 저자 cell metadata
- Nguyen TDT, Lee AJ, Park HJ, et al. Pan-cancer single-cell RNA sequencing analysis refines multi-origin monocyte and macrophage lineages. *Cancer Immunol Res*. 2026;14(2):350–366.
  - Supplementary Table S3: C1QC / SPP1 / ISG15 TAM marker set (Phase 2a), C1QC 상주 계열·FN1⁺/INHBA⁺ 보완 해석 (Phase 2b)
- Cheng S, Li Z, Gao R, et al. A pan-cancer single-cell transcriptional atlas of tumor infiltrating myeloid cells. *Cell*. 2021;184(3):792–809. (GSE154763)
- De Zuani M, Xue H, Park JS, et al. Single-cell and spatial transcriptomics analysis of non-small cell lung cancer. *Nat Commun*. 2024;15:4388. (E-MTAB-13530)
  - Visium spot QC(total UMI > 800), cell2location 파이프라인 참조

## TAM biology
- Zhang L, Li Z, Skrzypczynska KM, et al. Single-cell analyses inform mechanisms of myeloid-targeted therapies in colon cancer. *Cell*. 2020;181(2):442–459.
- Bill R, Wirapati P, Messemaker M, et al. CXCL9:SPP1 macrophage polarity identifies a network of cellular programs that control human cancers. *Science*. 2023;381(6657):515–524.
- Travaglini KJ, Nabhan AN, Penland L, et al. A molecular cell atlas of the human lung from single-cell RNA sequencing. *Nature*. 2020;587:619–625.

## Complement & interferon (Phase 4)
- Lood C, Gullstrand B, Truedsson L, et al. C1q inhibits immune complex-induced interferon-alpha production in plasmacytoid dendritic cells: a novel link between C1q deficiency and systemic lupus erythematosus pathogenesis. *Arthritis Rheum*. 2009;60(10):3081–3090. — C1q의 1형 IFN 억제 (H1 근거)
- Son M, Diamond B, Santiago-Schwarz F. Fundamental role of C1q in autoimmunity and inflammation. *Immunol Res*. 2015;63(1–3):101–106. — C1q의 면역 억제 기능 리뷰 (H1 근거)
- Eddens T, Parks OB, Lou D, et al. Monocyte production of C1q potentiates CD8⁺ T-cell function following respiratory viral infection. *Am J Respir Cell Mol Biol*. 2024;71(3):294–306. — C1q와 CD8⁺ T 세포 IFN-γ (H2 근거)
- Ling GS, Crawford G, Buang N, et al. C1q restrains autoimmunity and viral infection by regulating CD8⁺ T cell metabolism. *Science*. 2018;360(6388):558–563. — 반대 방향의 보고 (H2 근거)
- Strunk RC, Cole FS, Perlmutter DH, Colten HR. γ-Interferon increases expression of class III complement genes C2 and factor B in human monocytes and in murine fibroblasts transfected with human C2 and factor B genes. *J Biol Chem*. 1985;260(28):15280–15285. (PMID 2866182)
- Lappin DF, Birnie GD, Whaley K. Modulation by interferons of the expression of monocyte complement genes. *Biochem J*. 1990;268(2):387–392.
- Watanabe I, Horiuchi T, Fujita S. Role of protein kinase C activation in synthesis of complement components C2 and factor B in interferon-gamma-stimulated human fibroblasts, glioblastoma cell line A172 and monocytes. *Biochem J*. 1995;305(Pt 2):425–431. (PMID 7832755) — 사람 섬유아세포·단핵구에서 IFN-γ에 의한 C2 상향조절
- Liberzon A, Birger C, Thorvaldsdóttir H, et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst*. 2015;1(6):417–425.

## Methods & tools
- Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol*. 2018;19:15.
- Korsunsky I, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. *Nat Methods*. 2019;16:1289–1296.
- Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep*. 2019;9:5233.
- Stuart T, et al. Comprehensive integration of single-cell data. *Cell*. 2019;177(7):1888–1902. (HVG `seurat_v3`)
- Wolock SL, Lopez R, Klein AM. Scrublet: computational identification of cell doublets in single-cell transcriptomic data. *Cell Syst*. 2019;8(4):281–291.
- Tirosh I, et al. Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq. *Science*. 2016;352(6282):189–196. (`score_genes`)
- Andreatta M, Carmona SJ. UCell: robust and scalable single-cell gene signature scoring. *Comput Struct Biotechnol J*. 2021;19:3796–3798.
- Kleshchevnikov V, et al. Cell2location maps fine-grained cell types in spatial transcriptomics. *Nat Biotechnol*. 2022;40:661–671.
- Palla G, et al. Squidpy: a scalable framework for spatial omics analysis. *Nat Methods*. 2022;19:171–178.

## Statistics & interpretation
- Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B*. 1995;57(1):289–300.
- DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin Trials*. 1986;7(3):177–188.
- Aitchison J. *The Statistical Analysis of Compositional Data*. Chapman & Hall; 1986.
- Squair JW, et al. Confronting false discoveries in single-cell differential expression. *Nat Commun*. 2021;12:5692.
- van den Brink SC, et al. Single-cell sequencing reveals dissociation-induced gene expression in tissue subpopulations. *Nat Methods*. 2017;14:935–936.
- Denisenko E, et al. Systematic assessment of tissue dissociation and storage biases in single-cell and single-nucleus RNA-seq workflows. *Genome Biol*. 2020;21:130.
