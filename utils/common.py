# utils/common.py
import pandas as pd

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

