"""
Phase 3a. E-MTAB-13530 (De Zuani et al. 2024) Visium 데이터 로드, QC, sample 병합

Space Ranger output(filtered_feature_bc_matrix.h5 + spatial/) 구조를 섹션별로 읽어
tumor section들을 하나의 분석용 AnnData로 병합한다.

Section 명명 규칙 (ArrayExpress description 기준):
    P{patient}_T{n}  -> tumor section              (8 patients, 총 20 sections)
    P{patient}_B{n}  -> adjacent non-involved lung  (8 patients, 총 16 sections)
    D{donor}_{n}     -> healthy donor lung          (2 donors,  총 4 sections)
"""
from pathlib import Path
import scanpy as sc
import anndata as ad
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path('..').resolve()))
from utils.paths import *

TISSUE_TYPE_MAP = {"T": "tumor", "B": "adjacent_normal"}


def parse_section_id(section_id: str) -> dict:
    """section_id 예: 'P10_T1' -> patient='P10', tissue_type='tumor', replicate='T1'
    'D1_1' -> patient='D1', tissue_type='healthy_donor', replicate='1'
    """
    patient, rep = section_id.split("_")
    if section_id.startswith("D"):
        tissue_type = "healthy_donor"
    else:
        tissue_type = TISSUE_TYPE_MAP.get(rep[0], "unknown")
    return {"patient_id": patient, "tissue_type": tissue_type, "replicate": rep}


def load_section(section_dir: Path) -> ad.AnnData:
    """섹션 하나를 sc.read_visium으로 읽고 metadata/QC metric을 붙인다."""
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


def load_all_sections(raw_dir: Path = RAW_DIR) -> dict:
    section_dirs = sorted(p for p in raw_dir.iterdir() if p.is_dir())
    adatas = {}
    for section_dir in section_dirs:
        print(f"Loading {section_dir.name} ...")
        adatas[section_dir.name] = load_section(section_dir)
    return adatas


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


def filter_section(adata: ad.AnnData, min_counts: int = 500, min_genes: int = 200,
                    max_pct_mt: float = 20.0) -> ad.AnnData:
    """Visium은 spot 자체가 제한적인 자원이라 scRNA-seq보다 보수적인 threshold를 사용한다."""
    n_before = adata.n_obs
    sc.pp.filter_cells(adata, min_counts=min_counts)
    sc.pp.filter_cells(adata, min_genes=min_genes)
    adata = adata[adata.obs["pct_counts_mt"] < max_pct_mt].copy()
    sc.pp.filter_genes(adata, min_cells=3)
    print(f"  {adata.obs['section_id'].iloc[0]}: {n_before} -> {adata.n_obs} spots after QC "
          f"(min_counts={min_counts}, min_genes={min_genes}, max_pct_mt={max_pct_mt})")
    return adata


def build_filtered_checkpoints(raw_dir: Path = RAW_DIR, filtered_dir: Path = FILTERED_DIR,
                                min_counts: int = 500, min_genes: int = 200,
                                max_pct_mt: float = 20.0, limit: int | None = None):
    """섹션 하나씩 로드 -> QC -> filter -> 개별 h5ad로 즉시 저장 (resume 가능).
    이미 filtered_dir에 저장된 섹션은 건너뛴다. sandbox 호출 시간 제한(45s) 안에서
    여러 번 나눠 실행할 수 있도록 checkpoint 방식으로 만들었다."""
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
        adata = filter_section(adata, min_counts, min_genes, max_pct_mt)
        adata.write_h5ad(out_path)
        newly_done.append(section_id)
    remaining = [p.name for p in section_dirs if not (filtered_dir / f"{p.name}.h5ad").exists()]
    print(f"checkpoint done={len(done)+len(newly_done)}/{len(section_dirs)}, remaining={remaining}")
    return remaining


def merge_filtered_checkpoints(raw_dir: Path = RAW_DIR, filtered_dir: Path = FILTERED_DIR,
                                save_path: Path = MERGED_H5AD):
    """filtered_dir에 저장된 섹션별 h5ad를 모두 읽어 하나로 concat, 저장."""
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

    save_path.parent.mkdir(parents=True, exist_ok=True)
    merged.write_h5ad(save_path)
    print(f"Saved merged dataset: {merged.shape} -> {save_path}")
    return merged


def build_merged_dataset(raw_dir: Path = RAW_DIR, save_path: Path = MERGED_H5AD,
                          min_counts: int = 500, min_genes: int = 200,
                          max_pct_mt: float = 20.0, save_qc_summary: bool = True):
    """섹션별 로드 -> QC 요약 -> filter -> concat -> 저장까지 한 번에 수행 (작은 데이터셋용).
    섹션 수가 많거나 실행 환경에 시간 제한이 있으면 build_filtered_checkpoints() +
    merge_filtered_checkpoints() 조합을 사용할 것."""
    adatas = load_all_sections(raw_dir)
    summary_before = qc_summary(adatas)

    if save_qc_summary:
        QC_SUMMARY_CSV.parent.mkdir(parents=True, exist_ok=True)
        summary_before.to_csv(QC_SUMMARY_CSV, index=False)
        print(f"QC summary (filter 전) 저장: {QC_SUMMARY_CSV}")

    filtered = {
        sid: filter_section(a, min_counts, min_genes, max_pct_mt)
        for sid, a in adatas.items()
    }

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
