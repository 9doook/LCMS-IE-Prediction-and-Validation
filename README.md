# LCMS-IE-Prediction-and-Validation

# AI 기반 LC-MS 이온화 효율 예측 및 농도 검증

## 1. 프로젝트 소개

본 프로젝트는 비표적 LC-MS 분석에서 모든 분석 대상 물질의 표준물질을 확보하기 어렵다는 문제를 해결하기 위해 진행한 연구이다.

분자 구조 정보와 실험 조건을 활용하여 Random Forest 기반 이온화 효율 예측 모델을 개발하고, 예측된 이온화 효율을 응답계수(Response Factor, RF)로 변환하여 실제 농도를 추정할 수 있는지 검증하였다.

최종적으로 화합물별, 매트릭스별, 화학 계열별 예측 오차를 분석하여 반정량분석의 적용 가능성과 한계를 확인하였다.

## 2. 연구 목적

- 분자 구조 및 실험 조건을 활용한 이온화 효율 예측 모델 개발
- 입력 변수 조합에 따른 머신러닝 모델 성능 비교
- 외부 데이터를 활용한 이온화 효율 예측 성능 검증
- Calibrant 기반 회귀식을 활용한 농도 예측
- 화합물별 및 매트릭스별 예측 오차 분석
- 반정량분석의 적용 가능성 및 한계 평가

## 3. 연구 진행 과정

### Step 1. 데이터 수집 및 전처리

- 문헌 기반 이온화 효율 데이터 수집
- 결측값 및 중복 데이터 검토
- SMILES 기반 분자 구조 정보 처리
- 실험 조건 및 분자 특성 정보 정리

### Step 2. 분자 특성 추출

RDKit을 활용하여 다음과 같은 분자 특성을 추출하였다.

- Morgan Fingerprint (2,048 bits)
- 분자량 (Molecular Weight)
- LogP
- 극성 표면적 (TPSA)
- 수소결합 공여체 수 (HBD)
- 수소결합 수용체 수 (HBA)

### Step 3. 머신러닝 모델 개발

Random Forest 회귀 모델을 활용하여 이온화 효율(logIE)을 예측하였다.

| 모델 | 입력 변수 구성 |
|---|---|
| Model 1 | 실험 조건 + Fingerprint |
| Model 2 | 실험 조건 + Molecular Descriptor |
| Model 3 | 실험 조건 + Fingerprint + Molecular Descriptor |

입력 변수 조합에 따른 성능을 비교하여 Model 3를 최적 모델로 선정하였다.

### Step 4. 이온화 효율 외부 검증

학습 데이터와 중복되는 화합물 및 유효하지 않은 데이터를 검토하고, 외부 데이터에서 이온화 효율 예측 성능을 평가하였다.

### Step 5. Calibrant 기반 회귀식 구축

22종 calibrant의 132개 관측값을 활용하여 예측 logIE와 실험 logRF 사이의 선형 회귀식을 구축하였다.

- RF = Peak Area / Concentration
- logRF = 0.73609821 × predicted logIE + 10.95073360

회귀식의 결정계수(R²)는 0.7692이다.

### Step 6. 농도 예측 및 외부 검증

Calibrant 기반 회귀식을 analyte에 적용하여 응답계수를 예측하고, 실측 Peak Area를 이용하여 농도를 계산하였다.

- Predicted RF = 10^(Predicted logRF)
- Predicted Concentration = Peak Area / Predicted RF

Analyte의 실제 농도는 예측 완료 후 성능 평가에 사용하였다.

### Step 7. 오차 분석 및 적용 가능성 평가

- 화합물별 농도 예측 오차 분석
- 매트릭스별 농도 예측 오차 분석
- 화학 계열별 적용 가능성 분석
- 고오차 화합물 및 체계적 예측 편향 검토

## 4. 농도 검증 데이터 구성

| 구분 | 관측값 수 |
|---|---:|
| 전체 입력 데이터 | 2,530 |
| 역할 미기재 데이터 | 18 |
| Calibrant | 132 |
| Analyte | 2,380 |
| 유효 Analyte | 2,338 |
| Calibrant 중복 화합물 제외 후 | 2,268 |

최종 독립 농도 검증은 33종 화합물의 2,268개 관측값을 대상으로 수행하였다.

## 5. 연구 결과

### 5.1 이온화 효율 예측 성능

| 평가 단계 | R² | RMSE | MAE |
|---|---:|---:|---:|
| 최적 모델 평가 | 0.8754 | 0.4799 | 0.3196 |
| 공통 변수 모델 내부 검증 | 0.7870 | 0.6275 | 0.4523 |
| 외부 이온화 효율 검증 | 0.7923 | 0.5672 | 0.4262 |

각 평가 단계의 입력 변수 및 검증 데이터 구성에는 차이가 있다.

### 5.2 최종 농도 예측 성능

| 평가 지표 | 결과 |
|---|---:|
| 검증 화합물 수 | 33 |
| 검증 관측값 수 | 2,268 |
| 원농도 R² | 0.2522 |
| 로그 농도 R² | 0.6129 |
| 로그 농도 RMSE | 0.6790 |
| 중앙값 Fold Error | 2.1713 |
| 2배 오차 이내 비율 | 46.30% |
| 3배 오차 이내 비율 | 65.12% |


### 5.3 결과 시각화

#### 1. Calibrant 기반 logIE–logRF 회귀분석

![Calibrant Regression](figures/calibrant_logIE_vs_logRF.png)

22종 Calibrant의 132개 관측값을 활용하여 선형 회귀식을 구축하였으며, R²는 0.7692로 나타났다.

#### 2. 실제 농도와 예측 농도 비교

![Concentration Prediction](figures/analyte_actual_vs_predicted_concentration.png)

예측 응답계수와 실측 Peak Area를 활용하여 농도를 추정하였다. 최종 독립 검증에서 로그 농도 R²는 0.6129로 나타났다.

#### 3. 화합물별 농도 예측 오차

![Compound Fold Error](figures/compound별%20median_fold_error.png)

화합물별 중앙값 Fold Error를 비교하여 예측 성능의 차이와 반정량분석의 적용 한계를 확인하였다.

[전체 시각화 결과 확인](figures/)




## 6. 연구 과정에서의 개선 사항

초기에는 SMILES 그룹 기준으로 회귀식 구축 데이터와 검증 데이터를 분리하였다.

이후 원자료에 calibrant와 analyte의 실험적 역할이 구분되어 있음을 확인하고, calibrant만 활용하여 회귀식을 구축하도록 검증 방법을 수정하였다.

또한 calibrant와 analyte에 공통으로 포함된 tetraconazole을 최종 독립 평가에서 제외하여 화합물 중복에 따른 평가 편향을 줄였다.

## 7. 사용 기술

| 구분 | 사용 기술 |
|---|---|
| 프로그래밍 언어 | Python |
| 데이터 처리 | Pandas, NumPy |
| 분자 구조 분석 | RDKit |
| 머신러닝 | Scikit-learn |
| 이온화 효율 예측 | Random Forest Regression |
| 응답계수 예측 | Linear Regression |
| 데이터 시각화 | Matplotlib |

## 8. 연구 한계 및 향후 개선 방향

- 화합물별 예측 오차의 편차가 크게 나타남.
- 일부 화합물에서 체계적인 과대 또는 과소 예측이 관찰됨.
- 화학 계열별 보정 모델의 추가 검증이 필요함.
- 매트릭스 효과에 대한 세부 분석이 필요함.
- 학습 데이터의 다양성과 calibrant의 대표성을 개선할 필요가 있음.

## 9. 연구 의의

예측된 이온화 효율과 소수의 calibrant를 활용하여 개별 analyte의 농도를 추정할 수 있는 가능성을 확인하였다.

정밀 정량에는 여전히 한계가 있으나, 개별 표준물질 확보가 어려운 비표적 LC-MS 분석에서 AI 기반 반정량분석 방법의 적용 가능성과 개선 방향을 제시하였다.

## 10. 저장소 구성 및 실행 범위

본 저장소는 농도 검증 코드와 분석 결과를 중심으로 구성하였다.

이온화 효율 예측 모델의 학습 및 전처리 단계는 전체 연구 흐름을 설명하기 위해 포함하였으며, 해당 단계의 코드는 확보 및 공개 가능 여부에 따라 추가할 예정이다.

## 11. 참고문헌

- Quantification for non-targeted LC/MS screening without standard substances

## 연구 상세 문서

| 문서 | 내용 |
|---|---|
| [전체 연구 진행 과정](docs/project_workflow.md) | 연구 단계 및 전체 분석 흐름 |
| [연구 진행 및 개선 기록](docs/research_log.md) | 연구 과정에서 발견한 문제와 개선 방법 |
| [참고문헌 및 데이터 출처](docs/references.md) | 참고 자료 및 사용 라이브러리 |
| [회귀분석 결과](results/calibration/) | Calibrant 기반 회귀식 및 성능 |
| [농도 검증 결과](results/concentration/) | Analyte 농도 예측 및 외부 검증 |
| [오차 분석 결과](results/error_analysis/) | 화합물별 및 매트릭스별 분석 |
| [연구 결과 시각화](figures/) | 주요 연구 결과 그래프 |


## 실행 환경 및 실행 방법

### 1. 실행 환경

- Python 3
- Windows 또는 tkinter를 지원하는 데스크톱 환경

### 2. 필요 라이브러리 설치

```bash
pip install -r requirements.txt
```

### 3. 농도 검증 코드 실행

저장소의 최상위 폴더에서 다음 명령어를 실행한다.

```bash
python src/concentration_validation/calibrant_analyte_validation.py
```

### 4. 입력 데이터 선택

코드 실행 후 나타나는 파일 선택 창에서 다음 CSV 파일을 선택한다.

```text
data/processed/prediction_external_IE_prediction_result_with conc.csv
```

### 5. 분석 과정

입력 데이터를 바탕으로 다음 분석 과정이 수행된다.

1. 데이터 읽기 및 필수 변수 확인
2. 데이터 유효성 검사
3. Calibrant와 Analyte 분리
4. 중복 화합물 확인
5. 실험 응답계수 및 logRF 계산
6. logIE-logRF 선형 회귀분석
7. Analyte 농도 예측
8. 전체 및 독립 검증 성능 평가
9. 화합물별 및 매트릭스별 오차 분석
10. 분석 결과 및 그래프 저장

### 6. 결과 확인

현재 코드는 선택한 입력 CSV와 동일한 폴더에 분석 결과를 저장한다.

기존 입력 데이터 및 결과 파일을 보존하기 위해 별도의 실행 폴더에 입력 CSV를 복사한 후 실행하는 것을 권장한다.

본 저장소에서 재실행할 수 있는 범위는 농도 예측 및 검증 단계이다. 이온화 효율 예측 모델의 학습 과정 전체를 재현하기 위한 코드는 현재 포함되어 있지 않다.

기존 연구 수행 당시의 정확한 라이브러리 버전은 확인되지 않았다.



## 저장소 구조

```text
LCMS-IE-Prediction-and-Validation/
├── README.md
├── .gitignore
├── requirements.txt
│
├── src/
│   └── concentration_validation/
│       └── calibrant_analyte_validation.py
│
├── data/
│   └── processed/
│
├── results/
│   ├── calibration/
│   ├── concentration/
│   └── error_analysis/
│
├── figures/
│
└── docs/
    ├── project_workflow.md
    ├── research_log.md
    └── references.md
```

| 디렉터리 | 설명 |
|---|---|
| src | 농도 예측 및 검증 Python 코드 |
| data | 농도 검증용 입력 데이터 |
| results | 회귀분석, 농도 예측 및 오차 분석 결과 |
| figures | 연구 결과 시각화 |
| docs | 연구 진행 과정, 개선 기록 및 참고문헌 |
