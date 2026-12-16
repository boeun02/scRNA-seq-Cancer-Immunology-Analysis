from pathlib import Path

# Phase 1: GSE127465 로드 ~ broad annotation ~ MoMøDC 정제

BASE_DIR = Path('.') / 'dataset' / 'raw'                        
DATA_DIR = BASE_DIR / 'GSE127465_RAW'                                   # 원본 raw tsv 26개 (human_p*t*/p*b*)
H5AD_PATH = BASE_DIR / 'GSE127465_human_all.h5ad'                       # 26 sample 병합 raw count (QC 전)
RAW_LOGNORM_H5AD = BASE_DIR / 'GSE127465_human_raw_lognorm.h5ad'        # 전체 gene log-norm (HVG/scale 이전, subset 재분석 기준 입력)

SAVE_DIR = Path('.') / 'dataset'                                    
HUMAN_H5AD = SAVE_DIR / 'GSE127465_human_final.h5ad'                    # Phase1 최종: QC~Leiden~broad_celltype annotation 완료 (44,860 cells)
MOMDC_CANDIDATE_H5AD = SAVE_DIR / 'GSE127465_momdc_candidate.h5ad'      # broad에서 추출한 MoMøDC candidate cluster (정제 전)
REFINED_MACROPHAGE_H5AD = SAVE_DIR / 'GSE127465_macrophage_refined.h5ad'    # Fig5B score로 Mono/Mac/MonoDC 세분화한 결과
MAC_PRIMARY_INPUT_H5AD = SAVE_DIR / 'GSE127465_mac_primary_input.h5ad'   # Mac_like만 추출 → Phase2 TAM 분석 입력 (4,965 cells)
META_TSV = SAVE_DIR / 'phase1' / 'GSE127465_human_cell_metadata_54773x25.tsv.gz'    # Zilionis 저자 metadata (Library/Barcode/Major cell type/Tissue) - blood 판정·비면역 라벨 join용

XLSX_DIR = Path('.') / 'docs' / 'refer'                                 # 참조 논문 supplementary 보관
FIG5B_REFERENCE_XLSX = XLSX_DIR / 'mmc4.xlsx'                           # Zilionis 2019 supplementary: Fig5B reference state (hMac1-9/hMonoDC) score용

# ------------------------------------------------------------------------------

# Phase 2a: TAM subtype annotation ~ DEG ~ TME composition

MAC_SUB_H5AD = SAVE_DIR / 'GSE127465_mac_subtyped.h5ad'                 # 2a-1: Mac_like 재클러스터링 + 초기 tam_subtype (gene-set score)
MAC_DEG_H5AD = SAVE_DIR / 'GSE127465_mac_phase2a_deg.h5ad'              # 2a-2: DEG 검증 후 tam_subtype_final 확정 ← Phase3 reference 입력
MAC_DEG_REVISED_H5AD  = SAVE_DIR / 'GSE127465_mac_phase2a_deg_revised.h5ad'      # 2a-2: tam_subtype_final 확정 후 mixed cluster 이름 변경
MAC_TME_H5AD = SAVE_DIR / 'GSE127465_mac_phase2a_tme.h5ad'              # 2a-3: sample별 TAM/TME composition 계산 결과


# Phase 2b: pan-cancer 검증 (GSE154763, 8개 암종)

CSV_DIR = Path('.') / 'dataset' / 'phase2b'                             # GSE154763 원본 csv (암종별 metadata + normalized expression)           
LYM_META = CSV_DIR / 'GSE154763_LYM_metadata.csv.gz'                    # LYM 암종 예시 (나머지 7개 암종도 동일 패턴)
LYM_NM = CSV_DIR / 'GSE154763_LYM_normalized_expression.csv.gz'             
LYM_H5AD = CSV_DIR / 'GSE154763_LYM.h5ad'                               # csv -> AnnData 변환본
DEG_B_OVERLAP_CSV = CSV_DIR / "deg_b_signature_overlap_all.csv"         # canonical TAM 직접비교(DEG-B) overlap 전체
DEG_B_EXPECTED_OVERLAP_CSV = CSV_DIR / "deg_b_signature_overlap_expected.csv"   # DEG-B 기대 signature overlap

ALL_OUTER_H5AD = SAVE_DIR / 'GSE154763_all_outer.h5ad'                  # 8개 암종 병합 (outer join, 전체 gene 보존)  
ALL_INNER_H5AD = SAVE_DIR / 'GSE154763_all_inner.h5ad'                  # 8개 암종 병합 (inner join, 공통 gene)
ALL_MAC_H5AD = SAVE_DIR / 'GSE154763_all_mac.h5ad'                      # macrophage만 추출 + tam_subtype 매핑
ALL_MAC_SCORE_H5AD = SAVE_DIR / 'GSE154763_all_mac_score.h5ad'          # C1QC/SPP1/ISG15 marker score 계산본

# ------------------------------------------------------------------------------

# Phase 3: E-MTAB-13530 Visium spatial (De Zuani 2024)

BASE_P3 = Path('.') / 'dataset' / 'phase3'
MODEL_P3 = Path('.') / 'models' / 'phase3'
RAW_DIR = BASE_P3 / "raw"                                               # 섹션별 Space Ranger output (h5 + spatial/) — tumor 20 sections
FILTERED_DIR = BASE_P3 / "filtered"                                     # 섹션별 QC(UMI>800) 통과 checkpoint (.h5ad)
MERGED_H5AD = BASE_P3 / "E-MTAB-13530_tumor_merged.h5ad"                # 20섹션 병합 (spot-level, deconvolution 대상)
FIN_MERGED_H5AD = BASE_P3 / "E-MTAB-13530_tumor_final_merged.h5ad"      # 20섹션에서 P11_t3/t4 제외 후 병합 (spot-level, deconvolution 대상) -> 총 18섹션(final)
# 구 reference
REF_H5AD = BASE_P3 / 'GSE127465_tumor_reference.h5ad'                   # cell2location reference: 면역(Nguyen anchor)+비면역(Zilionis), tumor-only, blood 제외
SAMPLE_MAP_CSV= BASE_P3 / 'sample_to_library_tissue.csv'                # sample정수 → Library(p1t1) → tumor/blood 매핑표

REG_MODEL_DIR = MODEL_P3 / 'reg_model'                                  # Step A: NB regression 모델
C2L_MAP_DIR   = MODEL_P3 / 'c2l_map'                                    # Step B: spatial mapping 모델

REF_SIG_H5AD  = BASE_P3 / 'reference_signatures.h5ad'                   # Step A: signature 추정 붙은 reference
MAPPED_H5AD   = BASE_P3 / 'E-MTAB-13530_mapped.h5ad'                    # Step B: q05 cell abundance 매핑 (Phase 3-03 입력)
MAPPED_FIN_H5AD   = BASE_P3 / 'E-MTAB-13530_mapped_fin.h5ad'            # Step B: q05 cell abundance 매핑 최종 (Phase 3-03 입력) - anndata h5ad는 컬럼명에 '/' 미허용 -> replace로 처리

BASE_P3_PREPRO = Path('.') / 'dataset' / 'phase3' / 'prepro'
PHASE3_MERGE_H5AD = BASE_P3_PREPRO / 'phase3_merge_GSE127465.h5ad'      # Phase3-01: raw data 병합본 (QC/normalization/feature selection/embedding 전)          
P3_RAW_H5AD = BASE_P3_PREPRO / 'phase3_raw_GSE127465.h5ad'              # Phase3-01: raw data QC 후 FULL RAW 버전 (QC/normalization 후 / HVG 전)
SCRNA_PRE = BASE_P3_PREPRO / 'GSE127465_scrna_prepro.h5ad'              # Phase3-01: niche분석용 전처리 broad cell | QC/normalization/feature selection/embedding
SCRNA_PRE_FULL = BASE_P3_PREPRO / 'GSE127465_scrna_prepro_full.h5ad'    # Phase3-01: prepro 후 데이터 라벨 복원
P3_MYELOID_H5AD = BASE_P3_PREPRO / 'phase3_myeloid_GSE127465.h5ad'      # Phase3-01: niche분석용 전처리 중 myeloid cell
# 현 reference
P3_REFERENCE_H5AD = BASE_P3_PREPRO / 'phase3_reference_GSE127465.h5ad'  # Phase3-01: 최종 reference (myeloid + non-immune) — cell2location reference로 사용

# ------------------------------------------------------------------------------
# Phase 4: Complement & IFN 

BASE_P4 = Path('.') / 'dataset' / 'phase4'
P4_HALLMARK_GMT = BASE_P4 / 'h.all.v2026.2.Hs.symbols.gmt'               # MSigDB hallmark gene set

P4_CSV_DIR = Path('.') / 'dataset' / 'phase4'
P4_GENE_SETS_CSV = P4_CSV_DIR / 'phase4_gene_sets.csv'                   # Phase4 분석용 gene set (complement, IFN, TAM marker)
SCORES_CSV = P4_CSV_DIR / 'phase4_scores.csv'                            # Phase4 분석용 gene set score (C1q, IFN-α, IFN-γ)
P4_SENS_SCORES_CSV = P4_CSV_DIR / 'phase4_sensitivity_scores.csv'        # Phase4 분석용 민감도 점수 (C1q, IFN-α, IFN-γ)
P4_SENS_PER_PATIENT_CSV = P4_CSV_DIR / 'phase4_sensitivity_per_patient.csv'  # Phase4 03-2: 민감도별 subtype × 환자 부분상관 ρ
P4_SENS_COMPARE_CSV = P4_CSV_DIR / 'phase4_sensitivity_compare.csv'      # Phase4 03-2: 민감도 vs 주 분석 비교 (중앙값 ρ, 부호, BH p)
P4_SIZE_MATCH_CSV = P4_CSV_DIR / 'phase4_size_matched_random_IFNg.csv'   # Phase4 03-3: IFN-γ random size-matched sampling 결과

P4_DOUBLET_CSV = P4_CSV_DIR / 'phase4_doublet_scores.csv'                # Phase4 04: 전체 세포 Scrublet 점수 (제거 없이 점수만)
P4_DOUBLET_COMPARE_CSV = P4_CSV_DIR / 'phase4_doublet_compare.csv'       # Phase4 04: doublet 컷별 재분석 결과

# ------------------------------------------------------------------------------

# Docs / 결과물

DOC_BASE = Path('.') / 'docs'
DOC_XL = DOC_BASE / "results"
FIG_DIR = DOC_BASE / "figures"
QC_SUMMARY_CSV = DOC_XL / "p3_qc_summary_before_filter.csv"             # Phase3 섹션별 필터 전 QC 요약 (spot/gene/median counts)