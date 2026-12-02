# 분석에 쓰는 고정값. 값을 바꾸면 근거 주석도 같이 바꿀 것 -> 재현성 위해 자주 쓰는 값은 여기서 고정
# 노트북에서 봐야 이해되는 값은 노트북에 고정

# ===== common =====
CM_SEED = 42

# ===== Phase 4 =====
# 4-01 보체계 유전자 검출 규칙
P4_DETECT_BG_MAX = 0.8     # TAM 배경 최댓값: ISG15 TAM의 CD3E 검출률 (4-01 대조군 표)
P4_DETECT_MAIN_MIN = 12.6  # 확실한 발현의 최소 검출률: T cell의 CD3E (4-01 대조군 표)

P4_TAM_LABELS = ["C1QC-associated TAM", "SPP1-associated TAM", "ISG15-associated TAM"]