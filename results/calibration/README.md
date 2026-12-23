
# Calibrant 기반 회귀분석 결과

## 1. 분석 목적

AI 모델에서 예측한 이온화 효율(logIE)을 실험계의 응답계수(logRF)로 변환하기 위한 선형 회귀식을 구축하였다.

## 2. 분석 데이터

- Calibrant 화합물 수: 22종
- 전체 관측값: 132개
- 실험 조건: Solvent

## 3. 분석 방법

실측 Peak Area와 실제 농도를 활용하여 실험 응답계수를 계산하였다.

- RF = Peak Area / Concentration
- logRF = log10(RF)

예측 logIE를 독립변수로, 실험 logRF를 종속변수로 설정하여 선형 회귀분석을 수행하였다.

## 4. 최종 회귀식

predicted_logRF = 0.73609821 × predicted_logIE + 10.95073360

## 5. 회귀분석 성능

| 평가 지표 | 결과 |
|---|---:|
| R² | 0.7692 |
| RMSE | 0.6831 |
| MAE | 0.5581 |
| Slope | 0.7361 |
| Intercept | 10.9507 |

## 6. 결과 파일

| 파일명 | 설명 |
|---|---|
| calibrant_logIE_logRF_regression_summary.csv | 회귀식 및 주요 성능 지표 |
| calibrant_logRF_regression_data.csv | Calibrant별 RF 계산 및 회귀분석 결과 |

## 7. 결과 활용

구축된 회귀식을 analyte의 예측 logIE에 적용하여 응답계수를 추정하고, 실측 Peak Area를 이용하여 농도를 계산하였다.

본 단계의 회귀분석 성능은 calibrant의 logRF 적합 성능이며, analyte의 농도 예측 성능과 구분한다.
