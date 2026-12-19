# utils/common.py
import pandas as pd
import numpy as np

# 테이블 가독성 올려주는 함수 (칸 단위)
def highlight_cells(df, target_rows, target_cols, bg_max, main_min,
                    red="#f28b82", yellow="#f8b518", blue="#8ab4f8", gray="#696969"):
    styles = pd.DataFrame(f"background-color: {gray}", index=df.index, columns=df.columns)
    for r in target_rows:
        for c in target_cols:
            v = df.loc[r, c]
            if v >= main_min:
                styles.loc[r, c] = f"background-color: {red}"
            elif v > bg_max:
                styles.loc[r, c] = f"background-color: {yellow}"
            else:
                styles.loc[r, c] = f"background-color: {blue}"
    return styles


# 테이블 가독성 올려주는 함수 (행 단위)
def highlight_rows(row, flag_col, yellow="#f8b518", sub_flag_col=None, gray="#696969"):
    if row[flag_col]:
        style = f"background-color: {yellow}"   # 강조할 행
    elif sub_flag_col is not None and row[sub_flag_col]:
        style = f"background-color: {gray}"     # 그렇지 않은 행
    else:
        style = ""
    return [style] * len(row)


# 테이블 가독성 올려주는 함수 (열 단위)
def highlight_cols(col, main_flags, sub_flags,
                   red="#f28b82", yellow="#f8b518", blue="#8ab4f8", gray="#696969"):
    if col.name not in main_flags.index:
        style = f"background-color: {gray}"
    elif main_flags[col.name]:
        style = f"background-color: {red}"
    elif sub_flags[col.name]:
        style = f"background-color: {yellow}"
    else:
        style = f"background-color: {blue}"
    return [style] * len(col)

# 부분 Spearman 상관: x ~ y | covars
# 순위로 바꾼 뒤, covars로 설명되는 부분을 회귀로 빼고 남은 것(잔차)끼리 상관
def partial_spearman(df, x, y, covars):
    from scipy.stats import rankdata, pearsonr
    r = df[[x, y] + covars].apply(rankdata)
    Z = np.column_stack([np.ones(len(r))] + [r[c].values for c in covars])
    res_x = r[x].values - Z @ np.linalg.lstsq(Z, r[x].values, rcond=None)[0]
    res_y = r[y].values - Z @ np.linalg.lstsq(Z, r[y].values, rcond=None)[0]
    return pearsonr(res_x, res_y)[0]

# 환자 단위 분석: subtype × 환자별 부분상관 -> 환자 요약 -> Wilcoxon -> BH
def run_patient_level(scores, analyses):
    from scipy.stats import wilcoxon
    from statsmodels.stats.multitest import multipletests

    rows = []
    for name, sub, x, y, covars, tested in analyses:
        for pt in sorted(scores["patient"].unique()):
            d = scores[(scores["tam_subtype_final"] == sub) & (scores["patient"] == pt)]
            rows.append({"analysis": name, "subtype": sub, "patient": pt, "n": len(d),
                         "rho": partial_spearman(d, x, y, covars), "tested": tested})
    per_patient = pd.DataFrame(rows)

    summary = []
    for (name, sub), g in per_patient.groupby(["analysis", "subtype"], sort=False):
        rhos = g["rho"].values
        summary.append({"analysis": name, "subtype": sub, "median_rho": np.median(rhos),
                        "n_neg": (rhos < 0).sum(), "n_pos": (rhos > 0).sum(),
                        "p_wilcoxon": wilcoxon(rhos).pvalue, "tested": g["tested"].iloc[0]})
    summary = pd.DataFrame(summary)
    mask = summary["tested"]
    summary.loc[mask, "p_BH"] = multipletests(summary.loc[mask, "p_wilcoxon"], method="fdr_bh")[1]
    return per_patient, summary