"""
Phase 3a. E-MTAB-13530 (De Zuani et al. 2024) Visium 데이터 로드, QC, sample 병합

Space Ranger output(filtered_feature_bc_matrix.h5 + spatial/) 구조를 섹션별로 읽어
tumor section들을 하나의 분석용 AnnData로 병합한다.

본 스크립트는 RAW_DIR에 배치된 tumor 20 sections만 처리한다
(연구 질문: TAM subtype spatial niche → tumor 조직만 대상).

Section 명명 규칙 (ArrayExpress description 기준):
    P{patient}_T{n}  -> tumor section              (8 patients, 총 20 sections)
    P{patient}_B{n}  -> adjacent non-involved lung  (8 patients, 총 16 sections)
    D{donor}_{n}     -> healthy donor lung          (2 donors,  총 4 sections)

Spot QC 기준:
    원 논문(De Zuani et al. 2024)의 cell2location 파이프라인은 spot QC로
"total UMI counts > 800" 단일 컷오프만 적용한다(min_genes/mito 미명시).
    본 스크립트도 이를 따라 min_counts=800 단일 기준을 사용하며,
    mito 비율은 필터링하지 않고 기록만 한다.
    -> deconvolution 단계에서 cell2location이 gene을 재선택하므로
      merged panel의 gene 수(inner join 결과)는 임계 요소가 아니다.
"""
from pathlib import Path
import scanpy as sc
import anndata as ad
import pandas as pd
import sys
sys.path.insert(0, str(Path('..').resolve()))
from utils.paths import *

TISSUE_TYPE_MAP = {"T": "tumor", "B": "adjacent_normal"}


def parse_section_id(section_id: str) -> dict:
    patient, rep = section_id.split("_")
    if section_id.startswith("D"):
        tissue_type = "healthy_donor"
    else:
        tissue_type = TISSUE_TYPE_MAP.get(rep[0], "unknown")
    return {"patient_id": patient, "tissue_type": tissue_type, "replicate": rep}


# visium output을 섹션별로 읽어 AnnData로 반환 - 
def load_section(section_dir: Path) -> ad.AnnData:
    section_id = section_dir.name
    adata = sc.read_visium(str(section_dir))
    adata.var_names_make_unique()

    meta = parse_section_id(section_id)
    adata.obs["section_id"] = section_id
    for k, v in meta.items():
        adata.obs[k] = v
    adata.obs_names = [f"{section_id}_{bc}" for bc in adata.obs_names]

    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None)
    return adata

# 모든 섹션을 읽어옴
def load_all_sections(raw_dir: Path = RAW_DIR) -> dict:
    section_dirs = sorted(p for p in raw_dir.iterdir() if p.is_dir())
    adatas = {}
    for section_dir in section_dirs:
        print(f"Loading {section_dir.name} ...")
        adatas[section_dir.name] = load_section(section_dir)
    return adatas

# QC summary를 생성하여 DataFrame으로 반환
def qc_summary(adatas: dict) -> pd.DataFrame:
    rows = []
    for section_id, adata in adatas.items():
        rows.append({
            "section_id": section_id,
            "patient_id": adata.obs["patient_id"].iloc[0],
            "tissue_type": adata.obs["tissue_type"].iloc[0],
            "n_spots": adata.n_obs,
            "n_genes": adata.n_vars,
            "median_counts": adata.obs["total_counts"].median(),
            "median_genes": adata.obs["n_genes_by_counts"].median(),
            "median_pct_mt": adata.obs["pct_counts_mt"].median(),
        })
    return pd.DataFrame(rows).sort_values("section_id").reset_index(drop=True)

# 병합된 AnnData에서 섹션별 spot 수 / median QC 요약
def summarize_merged(adata) -> pd.DataFrame:

    g = adata.obs.groupby("section_id", observed=True)
    return pd.DataFrame({
        "patient_id": g["patient_id"].first(),
        "n_spots": g.size(),
        "median_counts": g["total_counts"].median(),
        "median_genes": g["n_genes_by_counts"].median(),
        "median_pct_mt": g["pct_counts_mt"].median(),
    }).reset_index()

# 저장시킨 section을 불러와 QC summary를 출력하고, min_counts 기준으로 필터링 후 다시 저장
def filter_section(adata: ad.AnnData, min_counts: int = 800) -> ad.AnnData:
    n_before = adata.n_obs
    sc.pp.filter_cells(adata, min_counts=min_counts)
    sc.pp.filter_genes(adata, min_cells=3)
    med_mt = adata.obs["pct_counts_mt"].median()
    print(f"  {adata.obs['section_id'].iloc[0]}: {n_before} -> {adata.n_obs} spots "
          f"(min_counts={min_counts}; median pct_mt={med_mt:.1f}%, 미필터)")
    return adata

# 필터링된 섹션을 생성하여 저장
def build_filtered_checkpoints(raw_dir: Path = RAW_DIR, filtered_dir: Path = FILTERED_DIR, min_counts: int = 800, limit: int | None = None):
    filtered_dir.mkdir(parents=True, exist_ok=True)
    section_dirs = sorted(p for p in raw_dir.iterdir() if p.is_dir())
    done, newly_done = [], []
    for section_dir in section_dirs:
        section_id = section_dir.name
        out_path = filtered_dir / f"{section_id}.h5ad"
        if out_path.exists():
            done.append(section_id)
            continue
        if limit is not None and len(newly_done) >= limit:
            break
        print(f"Processing {section_id} ...")
        adata = load_section(section_dir)
        adata = filter_section(adata, min_counts)
        adata.write_h5ad(out_path)
        newly_done.append(section_id)
    remaining = [p.name for p in section_dirs if not (filtered_dir / f"{p.name}.h5ad").exists()]
    print(f"checkpoint done={len(done)+len(newly_done)}/{len(section_dirs)}, remaining={remaining}")
    return remaining


def merge_filtered_checkpoints(raw_dir: Path = RAW_DIR, filtered_dir: Path = FILTERED_DIR, save_path: Path = MERGED_H5AD):
    section_dirs = sorted(p for p in raw_dir.iterdir() if p.is_dir())
    filtered = {}
    for section_dir in section_dirs:
        section_id = section_dir.name
        fp = filtered_dir / f"{section_id}.h5ad"
        if not fp.exists():
            raise FileNotFoundError(f"{section_id} not yet checkpointed at {fp}")
        filtered[section_id] = sc.read_h5ad(fp)

    merged = ad.concat(filtered, join="inner", label="section_id_batch", index_unique=None)
    merged.obs_names_make_unique()

    # uns['spatial'] 복원 — ad.concat()은 섹션별 uns 키 충돌 시 드롭하므로 별도 복원 필요
    spatial_dict = {}
    for section_dir in section_dirs:
        tmp = sc.read_visium(str(section_dir))
        tmp.var_names_make_unique()
        original_key = list(tmp.uns['spatial'].keys())[0]
        spatial_dict[section_dir.name] = tmp.uns['spatial'][original_key]
    merged.uns['spatial'] = spatial_dict

    save_path.parent.mkdir(parents=True, exist_ok=True)
    merged.write_h5ad(save_path)
    print(f"Saved merged dataset: {merged.shape} -> {save_path}")
    return merged

# 병합된 dataset을 생성하고 QC summary를 저장
def build_merged_dataset(raw_dir: Path = RAW_DIR, save_path: Path = MERGED_H5AD, min_counts: int = 800, save_qc_summary: bool = True):
    adatas = load_all_sections(raw_dir)
    summary_before = qc_summary(adatas)

    if save_qc_summary:
        QC_SUMMARY_CSV.parent.mkdir(parents=True, exist_ok=True)
        summary_before.to_csv(QC_SUMMARY_CSV, index=False)
        print(f"QC summary (filter 전) 저장: {QC_SUMMARY_CSV}")

    filtered = {sid: filter_section(a, min_counts) for sid, a in adatas.items()}

    merged = ad.concat(filtered, join="inner", label="section_id_batch", index_unique=None)
    merged.obs_names_make_unique()

    save_path.parent.mkdir(parents=True, exist_ok=True)
    merged.write_h5ad(save_path)
    print(f"Saved merged dataset: {merged.shape} -> {save_path}")

    return merged, summary_before


if __name__ == "__main__":
    remaining = build_filtered_checkpoints()
    if not remaining:
        merge_filtered_checkpoints()