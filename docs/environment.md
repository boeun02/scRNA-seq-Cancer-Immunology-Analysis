# Environment Setup

## 환경별 버전 고정 이슈
numpy 버전 차이(2.x vs 1.x)인해 다른 환경에서 leiden 클러스터 결과가 미세하게 달라질 수 있음.

numpy 버전 차이가 부동소수점 연산에 영향을 주고, 그게 neighbors → leiden으로 쌓이면서 클러스터 개수 차이까지 발생.

재현성 확보를 위해 **주요 패키지 버전 고정**:
- numpy==2.2.6
- scanpy==1.11.5  
- leidenalg==0.12.0
- scipy==1.15.2

## Python Version
- Python 3.10

---

## 기본 분석 환경 (Phase 1~3, spatial)

```bash
conda env create -f environment.yml
conda activate spatial
```

---

## cell2location 전용 환경 (Phase 3, 02_cell2location_deconvolution)

scvi-tools/torch가 scanpy·numpy 버전을 강하게 제약하므로 기본 환경과 분리.
torch는 기본 인덱스로 설치하면 CPU 버전이 잡히므로 아래 순서대로 설치:

```bash
conda env create -f environment_cell2loc.yml
conda activate cell2loc
pip install torch --index-url https://download.pytorch.org/whl/cu121
pip install cell2location[tutorials]
# VSCode가 conda env를 감지 못할 경우 아래 커널 등록 명령 실행 (GUI로 해도 된다)
python -m ipykernel install --user --name cell2loc --display-name "Python (cell2loc)"
```

Step B (spatial mapping)는 로컬 RTX 4060 8GB VRAM 한계로 Google Colab Pro (A100)에서 실행.  
동일 코드로 재현 가능하며 실행 환경은 Colab Pro 권장.

---

## environment.yml

```yaml
# window version
name: spatial
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - python=3.10
  - harmonypy
  - pip
  - pip:
    - setuptools<82    # squidpy 설치 전 먼저: pkg_resources 문제 방지
    - scanpy==1.11.5
    - scipy==1.15.2
    - numpy==2.2.6
    - pandas
    - scikit-misc
    - anndata
    - umap-learn
    - leidenalg==0.12.0
    - igraph
    - matplotlib
    - seaborn
    - scikit-learn
    - scikit-image
    - statsmodels
    - numba
    - h5py
    - tqdm
    - pynndescent
    - session-info2
    - upsetplot
    - openpyxl
    - squidpy
```

## environment_cell2loc.yml

```yaml
# Phase 3b: cell2location deconvolution 전용 환경
# 기존 spatial 환경과 분리 — scvi-tools/torch가 scanpy·numpy 버전을 강하게 제약함
# GPU: RTX 4060 (CUDA 12.1, 8GB VRAM)
name: cell2loc
channels:
  - conda-forge
  - defaults
dependencies:
  - python=3.10
  - pip
  - pip:
      - ipykernel
```

---

## 패키지 역할

| 패키지 | 역할 |
|--------|------|
| scanpy | scRNA-seq 분석 핵심 라이브러리 |
| anndata | scRNA-seq 데이터 구조 (AnnData 객체) |
| harmonypy | 배치 보정 (샘플 간 기술적 편차 제거) |
| umap-learn | UMAP 차원 축소 |
| leidenalg | Leiden 클러스터링 알고리즘 |
| igraph | 그래프 기반 클러스터링 지원 |
| pynndescent | KNN 그래프 생성 (UMAP 전처리) |
| scikit-misc | HVG 선택 (seurat_v3 방식) |
| numba | 연산 가속 |
| scipy / numpy | 수치 연산 |
| pandas | 데이터프레임 처리 |
| matplotlib / seaborn | 시각화 |
| scikit-learn | 머신러닝 유틸리티 |
| scikit-image | 이미지 처리 (Phase 3) |
| statsmodels | 통계 분석 |
| h5py | h5ad 파일 입출력 |
| tqdm | 진행률 표시 |
| session-info2 | 분석 환경 버전 기록 |
| upsetplot | 집합 교집합 시각화 (UpSet plot) |
| openpyxl | Excel 파일 입출력 |
| cell2location | Bayesian spatial deconvolution (Phase 3) |
| torch (cu121) | GPU 연산 (cell2loc 환경 전용) |
| squidpy | Spatial transcriptomics neighborhood 분석 (Phase 3) |
| setuptools | Spatial transcriptomics 공간 이웃 분석 및 niche 정량화 (Phase 3) |


squidpy 설치 시 `setuptools<82` 선행 필요 — 상세 내용: Phase 3 트러블슈팅 Issue #6 참조