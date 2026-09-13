from pathlib import Path
import scanpy as sc
import anndata as ad
import pandas as pd
import sys
sys.path.insert(0, str(Path('..').resolve()))
from utils.paths import *
from scipy.stats import median_abs_deviation
import numpy as np

RANDOM_STATE = 42


def compute_qc_metrics(adata):
    # QC metric 계산. mt/ribo/hb 플래그 + calculate_qc_metrics
    adata.var['mt']   = adata.var_names.str.startswith('MT-')
    adata.var['ribo'] = adata.var_names.str.startswith(('RPS', 'RPL'))
    adata.var['hb']   = adata.var_names.str.contains(r'^HB[ABDEGMQZ]\d*(?!\w)')
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=['mt', 'ribo', 'hb'],
        percent_top=None, log1p=True, inplace=True,
    )
    return adata


def quality_control(adata, random_state=RANDOM_STATE, verbose=True):
    """
    Zilionis 2019 원논문 human 컷 추종 + Scrublet doublet 제거.
    - total_counts >= 300, pct_counts_mt < 20%  (논문값, 2개만)
    - MAD/n_genes 필터 미적용 (저자 permissive 의도 존중 — niche용 조성 충실도)
    - Scrublet: batch_key='library', random_state 고정
    """
    n0 = adata.n_obs

    # 1. hard cutoff — 논문값
    adata = adata[adata.obs['total_counts'] >= 300].copy()
    adata = adata[adata.obs['pct_counts_mt'] < 20].copy()
    n_hard = adata.n_obs

    # 2. Scrublet — random_state 고정 필수 (미고정 시 실행마다 결과 상이)
    sc.pp.scrublet(adata, batch_key='library', random_state=random_state)

    # 3. doublet 제거
    adata = adata[~adata.obs['predicted_doublet']].copy()
    n_final = adata.n_obs

    if verbose:
        dr = 100 * (n_hard - n_final) / n_hard
        print(f"[QC] {n0:,} -> hard(300/mt20) {n_hard:,} -> doublet제거 {n_final:,}")
        print(f"[QC] detected doublet rate: {dr:.2f}%  (Zilionis human 관찰: 1.2~5.4%)")

        if 'scrublet' in adata.uns:
            print(f"[QC] scrublet uns keys: {list(adata.uns['scrublet'].keys())}")

    return adata


def remove_blood(adata, verbose=True):
    assert 'tissue' in adata.obs, "tissue 컬럼 없음 — 병합 시 심었는지 확인"
    n0 = adata.n_obs
    vc = adata.obs['tissue'].value_counts()
    adata = adata[adata.obs['tissue'] == 'tumor'].copy()
    if verbose:
        print(f"[blood] {n0:,} -> tumor {adata.n_obs:,}  (제거 {n0-adata.n_obs:,})")
        print(f"[blood] 제거 전 분포: {vc.to_dict()}")
    return adata



def normalize_and_log1p(adata):
    sc.pp.filter_cells(adata, min_genes=1)
    adata.layers['counts'] = adata.X.copy()
    
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    
    return adata


def highly_variable_genes(adata):
    sc.pp.highly_variable_genes(
        adata, n_top_genes=2000, flavor='seurat_v3', subset=True
    )
    return adata