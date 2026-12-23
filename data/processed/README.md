
# 농도 검증용 입력 데이터

이온화 효율 예측 결과를 활용하여 LC-MS 농도 예측 및 외부 검증을 수행하기 위한 데이터이다.

## 데이터 구성

- 전체 관측값: 2,530행
- 전체 변수: 2,064개
- Calibrant: 132행
- Analyte: 2,380행
- 역할 미기재 데이터: 18행

## 입력 파일

prediction_external_IE_prediction_result_with conc.csv

## 주요 변수

| 변수명 | 설명 |
|---|---|
| SMILES | 분자 구조 정보 |
| compound | 화합물 이름 |
| type | Calibrant 및 Analyte 구분 |
| matrix | 분석 매트릭스 |
| Area | LC-MS Peak Area |
| concentration | 실제 농도 |
| predicted_logIE | 예측 로그 이온화 효율 |
