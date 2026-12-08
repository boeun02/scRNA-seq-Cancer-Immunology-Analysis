# utils/common.py

# 테이블 가독성 올려주는 함수
def highlight_rows(row, flag_col, yellow="#f8b518", sub_flag_col=None, gray="#f0f0f0"):
    if row[flag_col]:
        style = f"background-color: {yellow}"   # 강조할 행
    elif sub_flag_col is not None and row[sub_flag_col]:
        style = f"background-color: {gray}"     # 그렇지 않은 행
    else:
        style = ""
    return [style] * len(row)