
# 연구 결과 시각화

## 1. Calibrant 기반 회귀분석

![Calibrant Regression](calibrant_logIE_vs_logRF.png)

22종 Calibrant의 132개 관측값을 활용하여 예측 logIE와 실험 logRF 사이의 선형 회귀식을 구축하였다.

- R²: 0.7692
- RMSE: 0.6831
- MAE: 0.5581

## 2. 실제 농도와 예측 농도 비교

![Concentration Prediction](analyte_actual_vs_predicted_concentration.png)

실제 농도와 예측 농도를 비교하여 농도 추정 성능을 시각화하였다.

Calibrant 중복 화합물을 제외한 최종 독립 평가 결과는 다음과 같다.

- 검증 화합물: 33종
- 검증 관측값: 2,268개
- 로그 농도 R²: 0.6129
- 중앙값 Fold Error: 2.1713
- 3배 오차 이내 비율: 65.12%

## 3. 화합물별 농도 예측 오차

![Compound Fold Error](compound별%20median_fold_error.png)

화합물별 중앙값 Fold Error를 비교하여 농도 예측 성능의 차이를 확인하였다.

일부 화합물에서는 비교적 정확한 농도 추정이 가능했으나, 특정 화합물에서는 큰 과대 또는 과소 예측이 나타났다.

## 4. 시각화 결과 해석

본 연구에서는 회귀분석, 농도 예측 성능 및 화합물별 오차를 시각화하여 AI 기반 반정량분석의 적용 가능성과 한계를 검토하였다.

그래프별 평가 대상은 해당 그래프의 범례 및 원본 결과 파일을 기준으로 확인한다.
