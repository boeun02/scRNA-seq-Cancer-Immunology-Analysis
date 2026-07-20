from pathlib import Path

BASE_DIR = Path('.') / 'dataset' / 'raw'
DATA_DIR = BASE_DIR / 'GSE127465_RAW'
H5AD_PATH = BASE_DIR / 'GSE127465_human_all.h5ad'
RAW_LOGNORM_H5AD = BASE_DIR / 'GSE127465_human_raw_lognorm.h5ad'

SAVE_DIR = Path('.') / 'dataset'
HUMAN_H5AD = SAVE_DIR / 'GSE127465_human_final.h5ad'
MOMDC_CANDIDATE_H5AD = SAVE_DIR / 'GSE127465_momdc_candidate.h5ad'
REFINED_MACROPHAGE_H5AD = SAVE_DIR / 'GSE127465_macrophage_refined.h5ad'
MAC_PRIMARY_INPUT_H5AD = SAVE_DIR / 'GSE127465_mac_primary_input.h5ad'

XLSX_DIR = Path('.') / 'docs' / 'refer'
FIG5B_REFERENCE_XLSX = XLSX_DIR / 'mmc4.xlsx'

MAC_SUB_H5AD = SAVE_DIR / 'GSE127465_mac_subtyped.h5ad'
MAC_DEG_H5AD = SAVE_DIR / 'GSE127465_mac_phase2a_deg.h5ad'
MAC_TME_H5AD = SAVE_DIR / 'GSE127465_mac_phase2a_tme.h5ad'

CSV_DIR = Path('.') / 'dataset' / 'phase2b'
LYM_META = CSV_DIR / 'GSE154763_LYM_metadata.csv.gz'
LYM_NM = CSV_DIR / 'GSE154763_LYM_normalized_expression.csv.gz'
LYM_H5AD = CSV_DIR / 'GSE154763_LYM.h5ad'
DEG_B_OVERLAP_CSV = CSV_DIR / "deg_b_signature_overlap_all.csv"
DEG_B_EXPECTED_OVERLAP_CSV = CSV_DIR / "deg_b_signature_overlap_expected.csv"

ALL_OUTER_H5AD = SAVE_DIR / 'GSE154763_all_outer.h5ad'
ALL_INNER_H5AD = SAVE_DIR / 'GSE154763_all_inner.h5ad'
ALL_MAC_H5AD = SAVE_DIR / 'GSE154763_all_mac.h5ad'
ALL_MAC_SCORE_H5AD = SAVE_DIR / 'GSE154763_all_mac_score.h5ad'

# --------PHASE 3-----------
BASE_P3 = Path('.') / 'dataset' / 'phase3'
RAW_DIR = BASE_P3 / "raw"
FILTERED_DIR = BASE_P3 / "filtered"
MERGED_H5AD = BASE_P3 / "E-MTAB-13530_tumor_merged.h5ad"
QC_SUMMARY_CSV = BASE_P3 / "qc_summary_before_filter.csv"