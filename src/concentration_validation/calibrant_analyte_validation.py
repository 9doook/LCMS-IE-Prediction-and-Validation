import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import tkinter as tk
from tkinter import filedialog

from pathlib import Path
from sklearn.linear_model import LinearRegression
from sklearn.metrics import (
    r2_score,
    mean_squared_error,
    mean_absolute_error
)


# =====================================================
# 1. 입력 파일 선택
# =====================================================

root = tk.Tk()
root.withdraw()
root.attributes("-topmost", True)

print("\n농도 검증에 사용할 전체 CSV 파일을 선택하세요.")
print("필수 정보: type, predicted_logIE, Area, concentration")

selected_file = filedialog.askopenfilename(
    parent=root,
    title="전체 농도 검증 CSV 파일 선택",
    filetypes=[
        ("CSV files", "*.csv"),
        ("All files", "*.*")
    ]
)

root.destroy()

if not selected_file:
    raise ValueError("입력 파일이 선택되지 않았습니다.")

input_path = Path(selected_file)

# 결과는 선택한 CSV와 같은 폴더에 저장
base_dir = input_path.parent

print("\n==============================")
print("선택된 입력 파일")
print("==============================")
print(input_path)
print("\n결과 저장 폴더:")
print(base_dir)


# =====================================================
# 2. 기본 설정
# =====================================================

# RF = Area / Concentration
# logRF = log10(RF)
log_base = 10

# calibrant와 analyte 양쪽에 동시에 존재하는 화합물은
# 완전한 독립 검증으로 보기 어려우므로,
# strict validation 성능 계산에서는 기본적으로 제외한다.
exclude_overlap_from_strict_metrics = True


# =====================================================
# 3. 결과 저장 경로
# =====================================================

calibrant_output_path = (
    base_dir / "calibrant_logRF_regression_data.csv"
)

analyte_output_path = (
    base_dir / "analyte_concentration_prediction_result.csv"
)

excluded_type_output_path = (
    base_dir / "rows_excluded_missing_or_unknown_type.csv"
)

overlap_output_path = (
    base_dir / "calibrant_analyte_overlap_compounds.csv"
)

regression_summary_output_path = (
    base_dir / "calibrant_logIE_logRF_regression_summary.csv"
)

validation_metrics_output_path = (
    base_dir / "analyte_validation_metrics.csv"
)

compound_metrics_output_path = (
    base_dir / "analyte_compound_level_metrics.csv"
)

matrix_metrics_output_path = (
    base_dir / "analyte_matrix_level_metrics.csv"
)

regression_plot_output_path = (
    base_dir / "calibrant_logIE_vs_logRF.png"
)

concentration_plot_output_path = (
    base_dir / "analyte_actual_vs_predicted_concentration.png"
)


# =====================================================
# 4. CSV 자동 읽기 함수
# =====================================================

def read_csv_auto(path):
    encodings = [
        "utf-8-sig",
        "utf-8",
        "cp949",
        "euc-kr"
    ]

    for encoding in encodings:
        try:
            dataframe = pd.read_csv(
                path,
                encoding=encoding,
                low_memory=False
            )

            print(f"CSV 읽기 성공: {path.name}")
            print(f"사용 인코딩: {encoding}")

            return dataframe

        except UnicodeDecodeError:
            continue

    raise ValueError(
        f"CSV 파일을 읽지 못했습니다: {path}"
    )


# =====================================================
# 5. 컬럼 자동 탐색 함수
# =====================================================

def find_column(dataframe, candidates, description, required=True):
    """
    후보 컬럼명 중 실제 데이터에 존재하는 컬럼을 찾는다.
    대소문자와 앞뒤 공백은 무시한다.
    """

    normalized_columns = {
        str(column).strip().lower(): column
        for column in dataframe.columns
    }

    for candidate in candidates:
        normalized_candidate = (
            str(candidate)
            .strip()
            .lower()
        )

        if normalized_candidate in normalized_columns:
            selected_column = normalized_columns[
                normalized_candidate
            ]

            print(
                f"{description} 컬럼: {selected_column}"
            )

            return selected_column

    if required:
        print("\n현재 데이터 컬럼 목록:")
        print(dataframe.columns.tolist())

        raise ValueError(
            f"{description} 컬럼을 찾지 못했습니다."
        )

    return None


# =====================================================
# 6. 평가 지표 계산 함수
# =====================================================

def calculate_metrics(dataframe, actual_col, predicted_col):
    """
    실제 농도와 예측 농도가 모두 양수인 행만 사용하여
    raw concentration, log10 concentration, fold error를 계산한다.
    """

    temp = dataframe.copy()

    valid_mask = (
        temp[actual_col].notna()
        & temp[predicted_col].notna()
        & np.isfinite(temp[actual_col])
        & np.isfinite(temp[predicted_col])
        & (temp[actual_col] > 0)
        & (temp[predicted_col] > 0)
    )

    temp = temp.loc[valid_mask].copy()

    if len(temp) == 0:
        return {
            "N": 0,
            "R2": np.nan,
            "RMSE": np.nan,
            "MAE": np.nan,
            "log10_R2": np.nan,
            "log10_RMSE": np.nan,
            "log10_MAE": np.nan,
            "median_fold_error": np.nan,
            "mean_fold_error": np.nan,
            "within_2_fold_percent": np.nan,
            "within_3_fold_percent": np.nan
        }

    actual = temp[actual_col]
    predicted = temp[predicted_col]

    rmse = np.sqrt(
        mean_squared_error(actual, predicted)
    )

    mae = mean_absolute_error(
        actual, predicted
    )

    actual_log = np.log10(actual)
    predicted_log = np.log10(predicted)

    log_rmse = np.sqrt(
        mean_squared_error(
            actual_log,
            predicted_log
        )
    )

    log_mae = mean_absolute_error(
        actual_log,
        predicted_log
    )

    ratio = predicted / actual

    fold_error = np.maximum(
        ratio,
        1.0 / ratio
    )

    if len(temp) >= 2:
        r2 = r2_score(
            actual,
            predicted
        )

        log_r2 = r2_score(
            actual_log,
            predicted_log
        )
    else:
        r2 = np.nan
        log_r2 = np.nan

    return {
        "N": len(temp),
        "R2": r2,
        "RMSE": rmse,
        "MAE": mae,
        "log10_R2": log_r2,
        "log10_RMSE": log_rmse,
        "log10_MAE": log_mae,
        "median_fold_error": float(
            np.median(fold_error)
        ),
        "mean_fold_error": float(
            np.mean(fold_error)
        ),
        "within_2_fold_percent": float(
            np.mean(fold_error <= 2.0) * 100
        ),
        "within_3_fold_percent": float(
            np.mean(fold_error <= 3.0) * 100
        )
    }


# =====================================================
# 7. 파일 읽기
# =====================================================

if not input_path.exists():
    raise FileNotFoundError(
        f"입력 파일을 찾지 못했습니다.\n"
        f"확인 경로: {input_path}"
    )

df = read_csv_auto(input_path)

df.columns = (
    df.columns
    .astype(str)
    .str.strip()
)

# 원본 행 번호 보존
df["original_row_index"] = df.index


# =====================================================
# 8. 필요한 컬럼 찾기
# =====================================================

type_col = find_column(
    dataframe=df,
    candidates=[
        "type",
        "Type",
        "data_type",
        "Data Type",
        "role"
    ],
    description="type"
)

predicted_logie_col = find_column(
    dataframe=df,
    candidates=[
        "predicted_logIE",
        "Predicted_logIE",
        "predicted LogIE",
        "Predicted LogIE",
        "prediction_logIE",
        "IE_prediction",
        "predicted_IE"
    ],
    description="Predicted logIE"
)

area_col = find_column(
    dataframe=df,
    candidates=[
        "Area",
        "area",
        "Peak Area",
        "Peak_Area",
        "peak_area",
        "peakarea",
        "Response",
        "Signal",
        "Intensity"
    ],
    description="Area"
)

actual_concentration_col = find_column(
    dataframe=df,
    candidates=[
        "Concentration",
        "concentration",
        "Actual Concentration",
        "Actual_Concentration",
        "actual_concentration",
        "Known Concentration",
        "Known_Concentration",
        "known_concentration",
        "Conc",
        "Conc.",
        "농도",
        "실제 농도"
    ],
    description="실제 concentration"
)

compound_col = find_column(
    dataframe=df,
    candidates=[
        "compound",
        "Compound",
        "Compound Name",
        "compound_name",
        "Name",
        "name"
    ],
    description="compound",
    required=False
)

smiles_col = find_column(
    dataframe=df,
    candidates=[
        "SMILES",
        "smiles",
        "Canonical_SMILES",
        "canonical_smiles"
    ],
    description="SMILES",
    required=False
)

matrix_col = find_column(
    dataframe=df,
    candidates=[
        "matrix",
        "Matrix",
        "sample_matrix",
        "Sample Matrix"
    ],
    description="matrix",
    required=False
)


# =====================================================
# 9. 숫자형 변환
# =====================================================

df[predicted_logie_col] = pd.to_numeric(
    df[predicted_logie_col],
    errors="coerce"
)

df[area_col] = pd.to_numeric(
    df[area_col],
    errors="coerce"
)

df[actual_concentration_col] = pd.to_numeric(
    df[actual_concentration_col],
    errors="coerce"
)


# =====================================================
# 10. type 정리 및 calibrant / analyte 분리
# =====================================================

df["_normalized_type"] = (
    df[type_col]
    .astype(str)
    .str.strip()
    .str.lower()
)

calibrant_mask = (
    df["_normalized_type"] == "calibrant"
)

analyte_mask = (
    df["_normalized_type"] == "analyte"
)

calibrant_raw_df = df.loc[
    calibrant_mask
].copy()

analyte_raw_df = df.loc[
    analyte_mask
].copy()

excluded_type_df = df.loc[
    ~(calibrant_mask | analyte_mask)
].copy()

print("\n========================================")
print("type 기준 데이터 분리")
print("========================================")

print("전체 데이터 수:", len(df))
print("Calibrant 행 수:", len(calibrant_raw_df))
print("Analyte 행 수:", len(analyte_raw_df))
print(
    "type 결측/기타로 제외된 행 수:",
    len(excluded_type_df)
)

if len(calibrant_raw_df) == 0:
    raise ValueError(
        "type='calibrant' 데이터가 없습니다."
    )

if len(analyte_raw_df) == 0:
    raise ValueError(
        "type='analyte' 데이터가 없습니다."
    )


# =====================================================
# 11. calibrant / analyte 화합물 중복 확인
# =====================================================

overlap_compounds = []

if compound_col is not None:

    calibrant_compounds = set(
        calibrant_raw_df[compound_col]
        .dropna()
        .astype(str)
        .str.strip()
    )

    analyte_compounds = set(
        analyte_raw_df[compound_col]
        .dropna()
        .astype(str)
        .str.strip()
    )

    overlap_compounds = sorted(
        calibrant_compounds
        & analyte_compounds
    )

    overlap_df = pd.DataFrame({
        "overlap_compound": overlap_compounds
    })

    overlap_df.to_csv(
        overlap_output_path,
        index=False,
        encoding="utf-8-sig"
    )

    print("\n========================================")
    print("Calibrant / Analyte 중복 확인")
    print("========================================")
    print(
        "중복 화합물 수:",
        len(overlap_compounds)
    )

    if overlap_compounds:
        print("중복 화합물:")
        for compound in overlap_compounds:
            print(" -", compound)

else:
    overlap_df = pd.DataFrame(
        columns=["overlap_compound"]
    )

    overlap_df.to_csv(
        overlap_output_path,
        index=False,
        encoding="utf-8-sig"
    )

    print(
        "\ncompound 컬럼이 없어 calibrant/analyte "
        "화합물 중복 여부를 확인하지 못했습니다."
    )


# =====================================================
# 12. calibrant 중 회귀에 사용 가능한 데이터 선택
# =====================================================

calibrant_valid_mask = (
    calibrant_raw_df[predicted_logie_col].notna()
    & calibrant_raw_df[area_col].notna()
    & calibrant_raw_df[actual_concentration_col].notna()
    & np.isfinite(
        calibrant_raw_df[predicted_logie_col]
    )
    & np.isfinite(
        calibrant_raw_df[area_col]
    )
    & np.isfinite(
        calibrant_raw_df[actual_concentration_col]
    )
    & (
        calibrant_raw_df[area_col] > 0
    )
    & (
        calibrant_raw_df[
            actual_concentration_col
        ] > 0
    )
)

calibrant_df = calibrant_raw_df.loc[
    calibrant_valid_mask
].copy()

calibrant_excluded_df = calibrant_raw_df.loc[
    ~calibrant_valid_mask
].copy()

print("\n========================================")
print("Calibrant 유효 데이터 확인")
print("========================================")

print(
    "회귀에 사용 가능한 calibrant 행 수:",
    len(calibrant_df)
)

print(
    "값 문제로 제외된 calibrant 행 수:",
    len(calibrant_excluded_df)
)

if len(calibrant_df) < 3:
    raise ValueError(
        "logIE-logRF 회귀식을 만들 수 있는 "
        "유효 calibrant 데이터가 3개 미만입니다."
    )


# =====================================================
# 13. calibrant experimental RF 및 logRF 계산
# =====================================================

calibrant_df["experimental_RF"] = (
    calibrant_df[area_col]
    / calibrant_df[
        actual_concentration_col
    ]
)

calibrant_df["experimental_logRF"] = (
    np.log10(
        calibrant_df["experimental_RF"]
    )
)


# =====================================================
# 14. calibrant만 이용해 logIE -> logRF 회귀식 생성
# =====================================================

X_calibrant = calibrant_df[
    [predicted_logie_col]
]

y_calibrant = calibrant_df[
    "experimental_logRF"
]

linear_model = LinearRegression()

linear_model.fit(
    X_calibrant,
    y_calibrant
)

calibrant_df["fitted_logRF"] = (
    linear_model.predict(
        X_calibrant
    )
)

slope = float(
    linear_model.coef_[0]
)

intercept = float(
    linear_model.intercept_
)

calibration_r2 = r2_score(
    y_calibrant,
    calibrant_df["fitted_logRF"]
)

calibration_rmse = np.sqrt(
    mean_squared_error(
        y_calibrant,
        calibrant_df["fitted_logRF"]
    )
)

calibration_mae = mean_absolute_error(
    y_calibrant,
    calibrant_df["fitted_logRF"]
)

print("\n========================================")
print("Calibrant logIE-logRF 회귀 결과")
print("========================================")

print(
    f"Predicted logRF = "
    f"{slope:.8f} × predicted logIE "
    f"+ {intercept:.8f}"
)

print(f"Calibrant regression R²: {calibration_r2:.4f}")
print(f"Calibrant regression RMSE: {calibration_rmse:.4f}")
print(f"Calibrant regression MAE: {calibration_mae:.4f}")


# =====================================================
# 15. analyte 중 농도 예측 가능한 데이터 선택
# =====================================================
# 실제 concentration은 여기서 예측 가능 여부를 판단하는 데 사용하지 않는다.
# predicted logIE와 Area만 있으면 농도 예측 자체는 가능하다.

analyte_prediction_mask = (
    analyte_raw_df[predicted_logie_col].notna()
    & analyte_raw_df[area_col].notna()
    & np.isfinite(
        analyte_raw_df[predicted_logie_col]
    )
    & np.isfinite(
        analyte_raw_df[area_col]
    )
    & (
        analyte_raw_df[area_col] > 0
    )
)

analyte_df = analyte_raw_df.loc[
    analyte_prediction_mask
].copy()

analyte_prediction_excluded_df = (
    analyte_raw_df.loc[
        ~analyte_prediction_mask
    ].copy()
)

print("\n========================================")
print("Analyte 농도 예측 가능 데이터")
print("========================================")

print(
    "농도 예측 가능한 analyte 행 수:",
    len(analyte_df)
)

print(
    "predicted logIE/Area 문제로 제외된 analyte 행 수:",
    len(analyte_prediction_excluded_df)
)


# =====================================================
# 16. calibrant 회귀식을 analyte에 적용
# =====================================================

analyte_df["predicted_logRF"] = (
    linear_model.predict(
        analyte_df[
            [predicted_logie_col]
        ]
    )
)

analyte_df["predicted_RF"] = (
    10.0
    ** analyte_df["predicted_logRF"]
)

analyte_df["predicted_concentration"] = (
    analyte_df[area_col]
    / analyte_df["predicted_RF"]
)


# =====================================================
# 17. calibrant logIE 범위 내/외 확인
# =====================================================

calibrant_logie_min = calibrant_df[
    predicted_logie_col
].min()

calibrant_logie_max = calibrant_df[
    predicted_logie_col
].max()

analyte_df[
    "logIE_within_calibrant_range"
] = (
    analyte_df[predicted_logie_col]
    .between(
        calibrant_logie_min,
        calibrant_logie_max,
        inclusive="both"
    )
)

print("\nCalibrant predicted logIE 범위:")
print(
    f"{calibrant_logie_min:.4f} ~ "
    f"{calibrant_logie_max:.4f}"
)

print(
    "Analyte 중 calibrant logIE 범위 밖 행 수:",
    int(
        (
            ~analyte_df[
                "logIE_within_calibrant_range"
            ]
        ).sum()
    )
)


# =====================================================
# 18. 독립 검증 eligibility 표시
# =====================================================

analyte_df[
    "calibrant_analyte_compound_overlap"
] = False

if (
    compound_col is not None
    and len(overlap_compounds) > 0
):
    analyte_df[
        "calibrant_analyte_compound_overlap"
    ] = (
        analyte_df[compound_col]
        .astype(str)
        .str.strip()
        .isin(overlap_compounds)
    )

analyte_df[
    "strict_external_validation_eligible"
] = (
    ~analyte_df[
        "calibrant_analyte_compound_overlap"
    ]
)

if exclude_overlap_from_strict_metrics:
    strict_validation_df = analyte_df.loc[
        analyte_df[
            "strict_external_validation_eligible"
        ]
    ].copy()
else:
    strict_validation_df = analyte_df.copy()


# =====================================================
# 19. 실제 analyte concentration은 여기서 처음 평가용으로 사용
# =====================================================

evaluation_mask = (
    analyte_df[
        actual_concentration_col
    ].notna()
    & np.isfinite(
        analyte_df[
            actual_concentration_col
        ]
    )
    & (
        analyte_df[
            actual_concentration_col
        ] > 0
    )
    & analyte_df[
        "predicted_concentration"
    ].notna()
    & np.isfinite(
        analyte_df[
            "predicted_concentration"
        ]
    )
    & (
        analyte_df[
            "predicted_concentration"
        ] > 0
    )
)

evaluation_df = analyte_df.loc[
    evaluation_mask
].copy()

evaluation_df[
    "experimental_RF_for_evaluation"
] = (
    evaluation_df[area_col]
    / evaluation_df[
        actual_concentration_col
    ]
)

evaluation_df[
    "experimental_logRF_for_evaluation"
] = (
    np.log10(
        evaluation_df[
            "experimental_RF_for_evaluation"
        ]
    )
)

evaluation_df[
    "actual_log10_concentration"
] = np.log10(
    evaluation_df[
        actual_concentration_col
    ]
)

evaluation_df[
    "predicted_log10_concentration"
] = np.log10(
    evaluation_df[
        "predicted_concentration"
    ]
)

evaluation_df[
    "predicted_actual_concentration_ratio"
] = (
    evaluation_df[
        "predicted_concentration"
    ]
    / evaluation_df[
        actual_concentration_col
    ]
)

evaluation_df[
    "absolute_fold_error"
] = np.maximum(
    evaluation_df[
        "predicted_actual_concentration_ratio"
    ],
    1.0
    / evaluation_df[
        "predicted_actual_concentration_ratio"
    ]
)

evaluation_df[
    "prediction_direction"
] = np.where(
    evaluation_df[
        "predicted_actual_concentration_ratio"
    ] > 1,
    "overprediction",
    np.where(
        evaluation_df[
            "predicted_actual_concentration_ratio"
        ] < 1,
        "underprediction",
        "exact"
    )
)


# =====================================================
# 20. analyte 결과에 평가용 컬럼 결합
# =====================================================

numeric_evaluation_columns = [
    "experimental_RF_for_evaluation",
    "experimental_logRF_for_evaluation",
    "actual_log10_concentration",
    "predicted_log10_concentration",
    "predicted_actual_concentration_ratio",
    "absolute_fold_error"
]

# 숫자형 평가 컬럼
for column in numeric_evaluation_columns:
    if column not in analyte_df.columns:
        analyte_df[column] = np.nan

# 문자열이 들어가는 컬럼은 object dtype으로 생성
if "prediction_direction" not in analyte_df.columns:
    analyte_df["prediction_direction"] = pd.Series(
        pd.NA,
        index=analyte_df.index,
        dtype="object"
    )
else:
    analyte_df["prediction_direction"] = (
        analyte_df["prediction_direction"].astype("object")
    )

# 평가 결과 결합
for column in numeric_evaluation_columns:
    analyte_df.loc[
        evaluation_df.index,
        column
    ] = evaluation_df[column]

analyte_df.loc[
    evaluation_df.index,
    "prediction_direction"
] = evaluation_df["prediction_direction"].astype("object")


# =====================================================
# 21. 전체 analyte 성능 및 strict external validation 성능
# =====================================================

all_analyte_metrics = calculate_metrics(
    dataframe=analyte_df,
    actual_col=actual_concentration_col,
    predicted_col="predicted_concentration"
)

strict_metrics = calculate_metrics(
    dataframe=strict_validation_df,
    actual_col=actual_concentration_col,
    predicted_col="predicted_concentration"
)

print("\n========================================")
print("Analyte 농도 예측 성능")
print("========================================")

print("\n[전체 analyte]")
for key, value in all_analyte_metrics.items():
    print(f"{key}: {value}")

print("\n[Strict external validation]")
print(
    "calibrant와 동일 compound인 analyte를 "
    "성능 계산에서 제외"
)
for key, value in strict_metrics.items():
    print(f"{key}: {value}")


# =====================================================
# 22. compound별 성능 요약
# =====================================================

compound_metric_rows = []

if compound_col is not None:

    for compound_name, group_df in analyte_df.groupby(
        compound_col,
        dropna=False
    ):

        metrics = calculate_metrics(
            dataframe=group_df,
            actual_col=actual_concentration_col,
            predicted_col="predicted_concentration"
        )

        row = {
            "compound": compound_name,
            **metrics
        }

        if (
            "calibrant_analyte_compound_overlap"
            in group_df.columns
        ):
            row[
                "calibrant_analyte_overlap"
            ] = bool(
                group_df[
                    "calibrant_analyte_compound_overlap"
                ].any()
            )

        compound_metric_rows.append(row)

    compound_metrics_df = pd.DataFrame(
        compound_metric_rows
    )

    compound_metrics_df = (
        compound_metrics_df
        .sort_values(
            "median_fold_error",
            ascending=True,
            na_position="last"
        )
    )

    compound_metrics_df.to_csv(
        compound_metrics_output_path,
        index=False,
        encoding="utf-8-sig"
    )


# =====================================================
# 23. matrix별 성능 요약
# =====================================================

matrix_metric_rows = []

if matrix_col is not None:

    for matrix_name, group_df in analyte_df.groupby(
        matrix_col,
        dropna=False
    ):

        metrics = calculate_metrics(
            dataframe=group_df,
            actual_col=actual_concentration_col,
            predicted_col="predicted_concentration"
        )

        row = {
            "matrix": matrix_name,
            **metrics
        }

        matrix_metric_rows.append(row)

    matrix_metrics_df = pd.DataFrame(
        matrix_metric_rows
    )

    matrix_metrics_df.to_csv(
        matrix_metrics_output_path,
        index=False,
        encoding="utf-8-sig"
    )


# =====================================================
# 24. 결과 역할 표시
# =====================================================

calibrant_df["data_role"] = (
    "calibrant_used_for_logRF_regression"
)

calibrant_excluded_df["data_role"] = (
    "calibrant_excluded_invalid_values"
)

analyte_df["data_role"] = (
    "analyte_concentration_predicted"
)

analyte_prediction_excluded_df[
    "data_role"
] = (
    "analyte_excluded_prediction_unavailable"
)

excluded_type_df["data_role"] = (
    "excluded_missing_or_unknown_type"
)


# =====================================================
# 25. 결과 CSV 저장
# =====================================================

calibrant_result_df = pd.concat(
    [
        calibrant_df,
        calibrant_excluded_df
    ],
    axis=0
).sort_values(
    "original_row_index"
)

calibrant_result_df.to_csv(
    calibrant_output_path,
    index=False,
    encoding="utf-8-sig"
)

analyte_result_df = pd.concat(
    [
        analyte_df,
        analyte_prediction_excluded_df
    ],
    axis=0
).sort_values(
    "original_row_index"
)

analyte_result_df.to_csv(
    analyte_output_path,
    index=False,
    encoding="utf-8-sig"
)

excluded_type_df.to_csv(
    excluded_type_output_path,
    index=False,
    encoding="utf-8-sig"
)


# =====================================================
# 26. 회귀식 요약 저장
# =====================================================

regression_summary_df = pd.DataFrame({
    "item": [
        "input_file",
        "calibration_definition",
        "validation_definition",
        "logRF_definition",
        "log_base",
        "calibrant_row_N",
        "analyte_row_N",
        "calibrant_unique_compounds",
        "analyte_unique_compounds",
        "calibrant_analyte_overlap_compound_N",
        "overlap_compounds",
        "slope",
        "intercept",
        "regression_equation",
        "calibrant_logIE_min",
        "calibrant_logIE_max",
        "calibrant_regression_R2",
        "calibrant_regression_RMSE",
        "calibrant_regression_MAE"
    ],
    "value": [
        input_path.name,
        "type == calibrant",
        "type == analyte",
        "RF = Area / Concentration",
        log_base,
        len(calibrant_df),
        len(analyte_df),
        (
            calibrant_df[compound_col].nunique()
            if compound_col is not None
            else np.nan
        ),
        (
            analyte_df[compound_col].nunique()
            if compound_col is not None
            else np.nan
        ),
        len(overlap_compounds),
        "; ".join(overlap_compounds),
        slope,
        intercept,
        (
            f"predicted_logRF = "
            f"{slope:.8f} * predicted_logIE "
            f"+ {intercept:.8f}"
        ),
        calibrant_logie_min,
        calibrant_logie_max,
        calibration_r2,
        calibration_rmse,
        calibration_mae
    ]
})

regression_summary_df.to_csv(
    regression_summary_output_path,
    index=False,
    encoding="utf-8-sig"
)


# =====================================================
# 27. analyte 검증 지표 저장
# =====================================================

validation_metrics_rows = []

for scope_name, metrics in [
    ("all_analytes", all_analyte_metrics),
    (
        "strict_external_validation_excluding_overlap",
        strict_metrics
    )
]:
    for metric_name, value in metrics.items():
        validation_metrics_rows.append({
            "scope": scope_name,
            "metric": metric_name,
            "value": value
        })

validation_metrics_df = pd.DataFrame(
    validation_metrics_rows
)

validation_metrics_df.to_csv(
    validation_metrics_output_path,
    index=False,
    encoding="utf-8-sig"
)


# =====================================================
# 28. calibrant logIE vs logRF 회귀 그래프
# =====================================================

plt.figure(figsize=(7, 5))

plt.scatter(
    calibrant_df[predicted_logie_col],
    calibrant_df["experimental_logRF"],
    alpha=0.65,
    label="Calibrants"
)

x_line = np.linspace(
    calibrant_df[
        predicted_logie_col
    ].min(),
    calibrant_df[
        predicted_logie_col
    ].max(),
    200
)

y_line = (
    slope * x_line
    + intercept
)

plt.plot(
    x_line,
    y_line,
    linestyle="--",
    label="Linear regression"
)

plt.xlabel("Predicted logIE")
plt.ylabel("Experimental logRF")

plt.title(
    "Calibrant: Predicted logIE vs Experimental logRF\n"
    f"logRF = {slope:.4f} × logIE "
    f"+ {intercept:.4f}, "
    f"R² = {calibration_r2:.4f}"
)

plt.legend()
plt.tight_layout()

plt.savefig(
    regression_plot_output_path,
    dpi=300,
    bbox_inches="tight"
)

plt.show()
plt.close()


# =====================================================
# 29. analyte 실제 농도 vs 예측 농도 그래프
# =====================================================

graph_df = strict_validation_df.copy()

graph_mask = (
    graph_df[
        actual_concentration_col
    ].notna()
    & graph_df[
        "predicted_concentration"
    ].notna()
    & np.isfinite(
        graph_df[
            actual_concentration_col
        ]
    )
    & np.isfinite(
        graph_df[
            "predicted_concentration"
        ]
    )
    & (
        graph_df[
            actual_concentration_col
        ] > 0
    )
    & (
        graph_df[
            "predicted_concentration"
        ] > 0
    )
)

graph_df = graph_df.loc[
    graph_mask
].copy()

if len(graph_df) >= 2:

    plt.figure(figsize=(6, 6))

    plt.scatter(
        graph_df[
            actual_concentration_col
        ],
        graph_df[
            "predicted_concentration"
        ],
        alpha=0.6
    )

    graph_min = min(
        graph_df[
            actual_concentration_col
        ].min(),
        graph_df[
            "predicted_concentration"
        ].min()
    )

    graph_max = max(
        graph_df[
            actual_concentration_col
        ].max(),
        graph_df[
            "predicted_concentration"
        ].max()
    )

    plt.plot(
        [graph_min, graph_max],
        [graph_min, graph_max],
        linestyle="--",
        label="Ideal line"
    )

    if graph_min > 0:
        plt.xscale("log")
        plt.yscale("log")

    plt.xlabel("Actual concentration")
    plt.ylabel("Predicted concentration")

    plt.title(
        "Analyte Concentration Validation\n"
        f"log10 R² = "
        f"{strict_metrics['log10_R2']:.4f}, "
        f"Median fold error = "
        f"{strict_metrics['median_fold_error']:.3f}"
    )

    plt.legend()
    plt.tight_layout()

    plt.savefig(
        concentration_plot_output_path,
        dpi=300,
        bbox_inches="tight"
    )

    plt.show()
    plt.close()


# =====================================================
# 30. 최종 출력
# =====================================================

print("\n========================================")
print("최종 실행 결과")
print("========================================")

print(
    "\n회귀식:\n"
    f"predicted logRF = "
    f"{slope:.8f} × predicted logIE "
    f"+ {intercept:.8f}"
)

print("\nCalibrant 회귀 데이터:")
print(calibrant_output_path)

print("\nAnalyte 농도 예측 결과:")
print(analyte_output_path)

print("\nCalibrant/Analyte 중복 화합물:")
print(overlap_output_path)

print("\n회귀식 요약:")
print(regression_summary_output_path)

print("\nAnalyte 전체/strict validation 성능지표:")
print(validation_metrics_output_path)

if compound_col is not None:
    print("\nCompound별 농도 예측 성능:")
    print(compound_metrics_output_path)

if matrix_col is not None:
    print("\nMatrix별 농도 예측 성능:")
    print(matrix_metrics_output_path)

print("\nCalibrant 회귀 그래프:")
print(regression_plot_output_path)

if len(graph_df) >= 2:
    print("\nAnalyte 농도 예측 검증 그래프:")
    print(concentration_plot_output_path)

print("\n코드 실행 완료")
