
# 농도 예측 오차 분석 및 적용 가능성 평가

## 1. 분석 목적

농도 예측 성능에 영향을 미치는 요인을 파악하기 위해 화합물별, 매트릭스별, 화학 계열별 예측 오차를 분석하였다.

이를 바탕으로 AI 기반 농도 예측 방법의 반정량적 활용 가능성과 적용 한계를 평가하였다.

## 2. 화합물별 오차 분석

화합물별 중앙값 Fold Error를 비교한 결과, 약 1.15~57.91의 범위에서 큰 성능 차이가 나타났다.

| 화합물 | 중앙값 Fold Error |
|---|---:|
| Halosulfuron-methy | 1.155 |
| Acetochlor | 1.206 |
| Paraoxon-methyl | 1.223 |
| Myclobutanil | 1.265 |
| Flurochloridone | 9.135 |
| Propamocarb | 10.940 |
| Tolclofos-methyl | 17.717 |
| Oxyfluorfen | 25.772 |
| Pyraclostrobin | 26.601 |
| Deoxynivalenol-15-acetate | 57.909 |

일부 화합물에서는 실제 농도와 비교적 유사한 예측 결과를 얻었으나, 특정 화합물에서는 체계적인 과대 또는 과소 예측이 관찰되었다.

## 3. 매트릭스별 오차 분석

Solvent와 6종 곡물 매트릭스를 대상으로 농도 예측 성능을 비교하였다.

| 매트릭스 | 관측값 수 | 중앙값 Fold Error |
|---|---:|---:|
| Barley | 335 | 2.149 |
| Maize | 330 | 2.273 |
| Oat | 333 | 2.200 |
| Rice | 335 | 2.066 |
| Rye | 334 | 2.032 |
| Solvent | 337 | 2.066 |
| Wheat | 334 | 1.985 |

매트릭스별 중앙값 Fold Error는 약 1.99~2.27로 나타났으며, 화합물별 오차에 비해 상대적으로 작은 차이를 보였다.

다만 이러한 결과만으로 매트릭스 효과가 존재하지 않는다고 결론 내릴 수는 없다.

## 4. 화학 계열별 적용 가능성

화합물의 화학적 특성에 따라 분류하고 계열별 농도 예측 성능을 비교하였다.

- Chloroacetanilide 계열
- Triazole 계열
- Organophosphorus 계열
- Carbamate 계열
- Aflatoxin 계열
- Trichothecene 계열

일부 화학 계열에서 상대적으로 우수한 예측 성능을 확인하였으나, 계열별 화합물 수가 제한적이므로 일반화에는 추가 검증이 필요하다.

## 5. 데이터 유효성 및 독립 검증

- 역할이 명확하지 않은 데이터 18행 제외
- 유효하지 않은 Peak Area를 포함한 Analyte 42행 제외
- Calibrant와 Analyte에 공통으로 포함된 tetraconazole 확인
- 중복 화합물의 관측값 70행을 최종 독립 평가에서 제외

최종 독립 평가는 33종 화합물의 2,268개 관측값을 대상으로 수행하였다.

단, 기존 화합물별 및 매트릭스별 성능 CSV는 중복 화합물을 포함한 전체 유효 Analyte 2,338행을 기준으로 작성되었다.

## 6. 결과 파일

| 파일명 | 설명 |
|---|---|
| analyte_compound_level_metrics.csv | 화합물별 농도 예측 성능 |
| analyte_matrix_level_metrics.csv | 매트릭스별 농도 예측 성능 |
| analyte_classification_and_applicability.xlsx | 화학 계열별 분류 및 적용 가능성 |
| calibrant_analyte_overlap_compounds.csv | Calibrant와 Analyte의 중복 화합물 |
| rows_excluded_missing_or_unknown_type.csv | 역할 미기재 및 미확인 데이터 |

## 7. 연구 한계 및 개선 방향

- 고오차 화합물의 분자 구조 및 물리화학적 특성 분석
- 화학 계열별 보정 회귀식의 적용 가능성 검토
- 학습 데이터의 다양성과 Calibrant의 대표성 개선
- 동일 화합물 및 농도 조건에서 매트릭스 효과 비교
- 이온화 효율 예측과 RF 변환 과정에서 발생하는 오차의 원인 분석

## 8. 결론

농도 예측 오차는 화합물에 따라 크게 달라졌으며, 일부 화합물에서는 체계적인 예측 편향이 나타났다.

본 연구는 AI 기반 반정량분석의 적용 가능성을 확인하는 동시에, 정밀 정량을 위해 추가적인 모델 개선과 검증이 필요함을 보여준다.
