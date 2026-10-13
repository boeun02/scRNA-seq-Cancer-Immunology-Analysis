from pathlib import Path
import scanpy as sc
import anndata as ad
import pandas as pd
import sys
sys.path.insert(0, str(Path('..').resolve()))
from utils.paths import *
from scipy.stats import median_abs_deviation
import numpy as np
import matplotlib.pyplot as plt
import harmonypy as hm


RANDOM_STATE = 42
BATCH_KEY='library' # 이거 아니면 sample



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


def quality_control(adata, batch_key=BATCH_KEY, random_state=RANDOM_STATE, verbose=True):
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
    sc.pp.scrublet(adata, batch_key=batch_key, random_state=random_state)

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


# blood 제거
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


def highly_variable_genes(adata, n_top_genes=5000, batch_key=None):
    sc.pp.highly_variable_genes(
        adata, 
        n_top_genes=n_top_genes, 
        flavor='seurat_v3', 
        layer='counts', 
        batch_key=batch_key
        # batch key를 넣을 경우 특정 sample이 너무 작아서 0이 많아 b'reciprocal condition number 에러가 발생
        # 추후 harmony등을 이용하여 batch correction을 해결할 예정이라 해당 단계에서 batch_key는 보류
    )
    return adata


def pca_and_embedding(adata, n_pcs=50, random_state=RANDOM_STATE):
    """
    [Legacy] Phase 1/2 및 Phase 3 broad 전처리에서 사용한 PCA.
    - adata.X를 in-place로 scale(z-score, clip=10)함 → 이후 X는 log-normalized가 아님
    - HVG masking은 scanpy 기본 동작에 의존(명시 X)
    - 사용 조건: PCA 이후 X를 발현값으로 쓰지 않는 경우에만.
      (dotplot / score_genes / DEG 필요하면 run_pca 사용)
    """
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=n_pcs, svd_solver='arpack', random_state=random_state)
    
    return adata


def run_pca(adata, n_pcs=50, random_state=RANDOM_STATE):
    """
    Subset 재클러스터링용 PCA (Phase 3 myeloid subclustering~).
    - HVG만 복사해서 scale → PCA, 결과(obsm/uns)만 원본에 기록
    - adata.X는 log-normalized 그대로 보존 → 이후 마커/score/DEG 계산 가능
    - scale 기준(mean/std)은 입력 adata(=subset) 내부에서 계산됨
    - 전처리 논리(scale + arpack PCA)는 legacy와 동일 → Phase 2 결과와 비교 가능
    - 전제: adata.var['highly_variable']가 해당 subset에서 재계산되어 있을 것
    """
    tmp = adata[:, adata.var['highly_variable']].copy()
    sc.pp.scale(tmp, max_value=10)
    sc.pp.pca(tmp, n_comps=n_pcs, svd_solver='arpack', random_state=random_state)
    adata.obsm['X_pca'] = tmp.obsm['X_pca']
    adata.uns['pca'] = tmp.uns['pca']  # variance ratio (elbow 판단용)
    
    return adata


def batch_correction(adata, batch_key=BATCH_KEY, random_state=RANDOM_STATE, n_pcs=50):
    # adata.obs[batch_key] = adata.obs_names.str.split('-').str[-1]
    assert batch_key in adata.obs, f"obs에 '{batch_key}' 컬럼 없음"
    
    # Harmony batch correction
    pca_result = adata.obsm['X_pca'][:, :n_pcs]
    meta = adata.obs[[batch_key]]
    ho = hm.run_harmony(pca_result, meta, vars_use=batch_key, random_state=random_state)
    
    # Harmony의 z_corr는 버전에 따라 n_pcs, n_cells 형태로 변환할 수 있으므로 shape 검증 후 저장
    Z_corr = ho.Z_corr
    if Z_corr.shape[0] != adata.n_obs and Z_corr.shape[1] == adata.n_obs:
        Z_corr = Z_corr.T

    assert Z_corr.shape[0] == adata.n_obs, f"Unexpected Harmony shape: {Z_corr.shape}"
    adata.obsm['X_pca_harmony'] = Z_corr
    
    print("Harmony done.")
    print("X_pca:", adata.obsm['X_pca'].shape)
    print("X_pca_harmony:", adata.obsm['X_pca_harmony'].shape)
    
    return adata

    """
    resolution 관련하여...
    
    - 원논문에서는 n_neighbors=5를 사용하여 cluster를 200개 가량으로 나누어서
      각 클러스터의 평균 발현에 특정 유전자가 얼마나 나타나는지를 가지고 라벨링을 했는데
      나는 그렇게 과분할 하여 클러스터링 할 이유가 없어서 phase1과 동일한 방식을 채택
      * 참고로 n_neighbors의 default값은 15이다 외부에서 받아 올 수도 있으니 param으로 선언한 것
      
    - phase1과는 다르게 clustree라는 알고리즘도 고려해보았으나
      역시 broad하게 나눌 type에서 R까지 사용하여 분석하는 것은 과하다고 판단
    """
def umap_and_clustering(adata, resolutions, n_pcs=14, random_state=RANDOM_STATE, n_neighbors=15, key_prefix='leiden'):
    resolutions = [resolutions] if np.isscalar(resolutions) else list(resolutions)
    
    sc.pp.neighbors(adata, use_rep='X_pca_harmony', n_neighbors=n_neighbors, n_pcs=n_pcs)
    sc.tl.umap(adata, random_state=random_state)
    
    keys=[]
    for r in resolutions:
        key = f'{key_prefix}_{r}'
        sc.tl.leiden(adata, resolution=r, random_state=random_state, key_added=key)
        keys.append(key)
    
    sc.pl.umap(adata, color=keys)
    
    return adata

