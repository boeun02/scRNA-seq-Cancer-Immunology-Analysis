# 분석에 쓰는 고정값. 값을 바꾸면 근거 주석도 같이 바꿀 것 -> 재현성 위해 자주 쓰는 값은 여기서 고정
# 노트북에서 봐야 이해되는 값은 노트북에 고정

# ===== common =====
CM_SEED = 42

# ===== 공통 (Phase 2c, 4) =====
# sample 번호 → library. Phase 2c(05) 매핑. blood 샘플(4,5,6,9,13,17,22,25)은 제외.
# 검증: 데이터로 찾은 blood 위치(FCN1 98~100%)가 Zilionis 구성(환자별 tumor 뒤 blood)과 일치
SAMPLE_TO_LIBRARY = {
    0: "p1t1", 1: "p1t2", 2: "p1t3", 3: "p1t4",
    7: "p2t1", 8: "p2t2",
    10: "p3t1", 11: "p3t2", 12: "p3t3",
    14: "p4t1", 15: "p4t2", 16: "p4t3",
    18: "p5t1", 19: "p5t2",
    20: "p6t1", 21: "p6t2",
    23: "p7t1", 24: "p7t2",
}

# ===== Phase 4 =====
# 4-01 보체계 유전자 검출 규칙
P4_DETECT_BG_MAX = 0.8     # TAM 배경 최댓값: ISG15 TAM의 CD3E 검출률 (4-01 대조군 표)
P4_DETECT_MAIN_MIN = 12.6  # 확실한 발현의 최소 검출률: T cell의 CD3E (4-01 대조군 표)

P4_TAM_LABELS = ["C1QC-associated TAM", "SPP1-associated TAM", "ISG15-associated TAM"]

P4_EXCLUDE_PATIENTS = ["p2"]   # TAM 샘플당 8~9개로 칸 구성 불가 (Phase 2c와 동일 기준)