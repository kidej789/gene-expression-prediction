# 약물 처리 뇌종양 세포의 유전자 발현량 예측
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/kidej789/gene-expression-prediction/blob/main/solution.ipynb)

기계학습실습 기말 개별 프로젝트입니다.

뇌종양(교모세포종) 세포주 LN229에 약물을 처리했을 때, 각 유전자의 **발현량(log2 정규화 값)** 이 얼마나 되는지 예측하는 회귀 문제입니다. NCBI GEO에 공개된 DRUG-seq 데이터(GSE214965)를 사용했고, 약물·처리 시간·실험 batch·시퀀싱 품질, 그리고 약물을 넣지 않은 대조군(DMSO)에서 계산한 유전자별 baseline 통계를 피처로 만들었습니다.

저의 전공인 인공지능데이터사이언스와 평소 관심 있던 경제, 생명, 환경 분야 중 어릴적 꿈이었던 생물정보분석가가 기억나, 생명 분야를 엮어 회귀 문제로 만들어 보고 싶어서 이 주제를 선택했습니다.

## 문제 정의
- 입력: 처리 약물, 약물 종류, 처리 시간, 실험 batch, 샘플의 시퀀싱 품질 2개, 유전자의 대조군 통계 4개 (피처 10개)
- 예측할 값: `expression` (유전자 발현량, log2 정규화 값, 1.29 ~ 8.72)
- 평가: RMSE (작을수록 좋음)
- 통과 기준: RMSE 0.75 이하
- 참고: train 평균으로 모두 예측하면 RMSE 1.24, "약물을 처리해도 대조군과 같다"고 가정하고 유전자의 대조군 평균으로 예측하면 0.82
- 한 행은 **약물 처리 샘플 1개 × 유전자 1개** 입니다. 실습과제의 "도시 × 날짜"처럼 "샘플 × 유전자" 형태로 만들었습니다. 약물 처리 샘플 152개(19종 약물 × 처리 시간 2 × 반복 4)와 무작위로 뽑은 유전자 300개를 짝지어 총 45,600행을 만들고, 7:3으로 나누어 train 31,920행, test 13,680행으로 사용했습니다.
- 정답의 약 36%는 "검출되지 않음"을 뜻하는 하한값(1.2856)에 몰려 있어, 한쪽으로 치우친 분포를 가집니다.
- 테스트 데이터의 모든 행(13,680개)에 대해 예측값을 제출해야 합니다.

## 저장소 파일
| 위치 | 설명 |
|---|---|
| `solution.ipynb` | 풀이 노트북. 실행 결과가 저장되어 있어 GitHub에서 바로 볼 수 있고, Colab에서 그대로 실행하면 학습부터 제출 파일 생성, 점수 확인까지 진행됨 |
| `build_dataset.py` | 원본 GEO 데이터로 train/test/sample_submission/solution을 만드는 스크립트 |
| `requirements.txt` | 사용 패키지 (numpy, pandas, scikit-learn) |
| `data/train.csv` | 학습 데이터 31,920행, 12열 (정답 `expression` 포함) |
| `data/test.csv` | 테스트 데이터 13,680행, 12열 (정답 없음, 첫 열이 index) |
| `data/sample_submission.csv` | 제출 양식. `index`, `expression` 두 열이고 `expression`은 0으로 채워져 있음 |
| `data/solution/solution.csv` | 테스트 데이터의 정답. 노트북 점수 확인 셀에서 RMSE를 계산할 때 사용 |
| `raw_data/GSE214965_*.txt.gz` | GEO 원본 파일 3개 (샘플 정보, 원시 read count, 정규화 발현량) |

노트북은 `data/train.csv`, `data/test.csv`, `data/sample_submission.csv`, `data/solution/solution.csv` 네 파일만 사용합니다. `raw_data`는 데이터를 다시 만들 때만 필요합니다.

## 컬럼
| 컬럼 | 설명 |
|---|---|
| `index` | 테스트 행 번호 (test.csv에만 있음) |
| `gene` | 유전자 이름 (식별용, 모델 입력에서는 제외) |
| `drug` | 처리한 약물 (19종) |
| `drug_type` | 약물 종류 (NAD: 신경계 약물, ONCD: 항암제, NEG: 음성 대조 약물) |
| `timepoint_h` | 약물 처리 후 시간 (6 또는 22시간) |
| `library` | 실험 batch (DS009, DS017) |
| `log_count_sum` | 샘플의 총 read 수(시퀀싱 깊이)의 log10 값 |
| `genes_detected` | 샘플에서 검출된 유전자 수 (샘플 품질) |
| `gene_dmso_mean` | 대조군(DMSO) 8개 샘플에서 이 유전자의 평균 발현량 (baseline) |
| `gene_dmso_std` | 대조군에서 이 유전자 발현량의 표준편차 |
| `gene_dmso_detect_rate` | 대조군에서 이 유전자가 검출된 샘플 비율 (0~1) |
| `gene_is_noncoding` | 비코딩 RNA 유전자 이름 패턴이면 1, 아니면 0 |
| `expression` | 발현량 (log2 정규화 값), 예측할 값 |

숫자형 7개(`timepoint_h`, `log_count_sum`, `genes_detected`, `gene_dmso_mean`, `gene_dmso_std`, `gene_dmso_detect_rate`, `gene_is_noncoding`), 문자형 3개(`drug`, `drug_type`, `library`)입니다.

## 실행 방법
결과를 확인하는 방법은 두 가지입니다. 실행 없이 코드와 결과만 보려면 방법 1, 직접 실행해 보려면 방법 2를 따르면 됩니다.

### 방법 1. GitHub에서 바로 보기 (실행 없이)
이 저장소에서 `solution.ipynb`를 누르면 브라우저에서 바로 코드와 실행 결과를 볼 수 있습니다. 설치나 로그인은 필요 없습니다.

https://github.com/kidej789/gene-expression-prediction/blob/main/solution.ipynb

노트북에는 실제로 실행한 결과가 저장되어 있어서 데이터 미리보기, 전처리 결과, 모델별 검증 RMSE, 점수 확인 셀의 테스트 RMSE(0.6705...)까지 확인할 수 있습니다. 노트북이 바로 안 보이거나 "Unable to render" 메시지가 나오면 새로고침하면 됩니다.

### 방법 2. Colab에서 직접 실행하기
**1) 노트북 열기**

다음 두 방법 중 하나로 엽니다.
- 이 README 맨 위의 **Open in Colab** 버튼을 누른다.
- 또는 브라우저 주소창에 아래 주소를 붙여 넣는다.
  https://colab.research.google.com/github/kidej789/gene-expression-prediction/blob/main/solution.ipynb

데이터 파일을 따로 내려받거나 Colab에 업로드할 필요는 없습니다.

**2) 전체 실행**

Colab 메뉴에서 **런타임 > 모두 실행**을 누릅니다. "이 노트북은 Google에서 작성하지 않았습니다"라는 경고가 뜨면 무시하고 **계속**을 누르면 됩니다. GPU는 필요 없고 기본 CPU 런타임으로 약 1~2분 걸립니다. CatBoost는 Colab에 기본으로 없어서 노트북 안의 `pip install catboost` 셀이 자동으로 설치하므로, 따로 설치할 필요는 없습니다.

**3) 셀별로 하는 일**
1. 첫 번째 코드 셀에서 이 저장소를 `git clone`하고 저장소 폴더(`/content/gene-expression-prediction`)로 이동한 뒤, `data/` 폴더에서 train, test, sample_submission을 읽습니다.
2. train을 출력해 데이터 모양과 컬럼 설명을 확인합니다.
3. train에서 정답 `expression`을 `train_y`로, 나머지를 `train_x`로 나눕니다. 유전자 이름(`gene`)은 식별용이라 입력에서 뺍니다.
4. 전처리(원-핫 인코딩, 컬럼 맞추기, 결측치·오류 코드 확인)를 합니다.
5. `pip install catboost`로 CatBoost를 설치하고, train의 20%를 검증용으로 떼어 평균값 예측, 대조군 baseline, Ridge, RandomForest, CatBoost를 비교합니다.
6. 가장 좋았던 CatBoost를 전체 train으로 학습합니다. 100회마다 학습 RMSE가 출력됩니다.
7. test를 예측하고, 예측값을 sample_submission의 `expression` 열에 넣어 `sample_submission.csv`로 저장합니다.
8. 점수확인 셀에서 `data/solution/solution.csv`의 정답과 비교해 테스트 RMSE를 출력하고, 샘플 품질별 오차도 확인합니다.

**4) 결과 확인**
- 점수확인 셀에 `TEST RMSE: 0.67...`(0.6706 전후)이 나오면 정상입니다. 라이브러리 버전에 따라 소수점 아래가 조금 다를 수 있습니다.
- 예측값이 채워진 제출 파일은 Colab 왼쪽 파일 패널의 `gene-expression-prediction/sample_submission.csv`에 저장됩니다. 오른쪽 클릭 > 다운로드로 받을 수 있습니다.

**참고: 다시 실행할 때**

같은 런타임에서 다시 **모두 실행**을 눌러도 됩니다. 첫 셀이 이미 받아 둔 저장소가 있으면 clone을 건너뛰고 그대로 데이터를 읽습니다.

**참고: 데이터를 처음부터 다시 만들 때**
```bash
pip install pandas scikit-learn
python build_dataset.py
```
저장소 폴더에서 실행하면 `raw_data/`의 원본을 읽어 `data/` 아래 CSV 4개가 다시 만들어집니다. 시드가 고정되어 있어 같은 결과가 나옵니다.

## 풀이
### 전처리
```python
train_x=pd.get_dummies(train_x)
test_x=pd.get_dummies(test_x)

train_x, test_x = train_x.align(test_x, join='left', axis=1, fill_value=0)

train_x=train_x.astype(float)
test_x=test_x.astype(float)
```
- **정답·식별 컬럼 분리**: `expression`은 `train_y`로 빼고, 식별용인 `gene`과 `index`는 입력에서 제외했습니다. 유전자 이름을 외우지 않고, 대조군 통계(baseline)로 예측하도록 하기 위해서입니다.
- **원-핫 인코딩**: `drug`, `drug_type`, `library` 같은 문자형 컬럼을 `get_dummies`로 0/1 컬럼으로 바꿨습니다. 전처리 후 컬럼 수는 31개입니다.
- **컬럼 맞추기**: `align(join='left')`로 test의 컬럼을 train 기준으로 맞추고, test에 없는 컬럼은 0으로 채웠습니다.
- **결측치·오류 코드 확인**: 이 데이터는 결측치와 오류 코드(-999, 9999)가 모두 0개라 별도 보정이 필요 없었습니다. 코드로 개수를 확인해 0임을 출력했습니다.

### 모델 비교
정답이 없는 test 대신 train의 20%를 검증 데이터로 떼어 여러 모델을 비교했습니다.
```python
from catboost import CatBoostRegressor
model=CatBoostRegressor(random_state=42, verbose=100)
model.fit(train_x, train_y)
pred=model.predict(test_x)
pred=np.clip(pred, train_y.min(), None)
```
- 가장 단순한 기준선(평균값, 대조군 baseline)에서 시작해 Ridge, RandomForest, CatBoost 순으로 복잡한 모델을 비교했고, 그중 오차가 가장 낮은 CatBoost를 최종 모델로 선택했습니다.
- 정답의 36%가 하한값에 몰려 있고 유전자·샘플 품질에 따라 값이 크게 달라지는 비선형 문제라서, 선형 모델보다 트리 기반 모델이 유리했습니다.
- `random_state=42`: 실행할 때마다 같은 결과가 나오도록 고정했습니다.
- `verbose=100`: 100회마다 학습 RMSE를 출력합니다. 반복 횟수는 기본값(1000회)이고, 학습 RMSE는 1.18(0회) → 0.69(100회) → 0.64(500회) → 0.61(1000회)로 줄었습니다.
- `np.clip`: 발현량에는 검출 하한값(1.2856)이 있으므로, 그보다 낮게 나온 예측은 하한값으로 맞췄습니다.

## 결과
| 방법 | 검증 RMSE |
|---|---|
| train 평균으로 예측 | 1.241 |
| 대조군(DMSO) baseline | 0.824 |
| Ridge | 0.748 |
| RandomForest | 0.703 |
| **CatBoost** | **0.693** |

| 최종 | RMSE |
|---|---|
| 통과 기준 | 0.75 |
| **CatBoost (Test)** | **0.67** (0.6706) |

통과 기준 0.75를 넘었고, 평균값으로 예측했을 때(1.24)보다 오차가 약 46% 줄었습니다.

CatBoost가 계산한 피처 중요도(값이 클수록 예측에 많이 쓰임)는 다음과 같았습니다.

| 순위 | 피처 | 중요도 |
|---|---|---|
| 1 | `gene_dmso_mean` (대조군 평균 발현량) | 58.1 |
| 2 | `gene_dmso_std` (대조군 표준편차) | 12.0 |
| 3 | `genes_detected` (검출 유전자 수 = 샘플 품질) | 10.2 |
| 4 | `log_count_sum` (시퀀싱 깊이) | 10.1 |
| 5 | `gene_dmso_detect_rate` (대조군 검출 비율) | 2.0 |

유전자마다 원래 발현량이 크게 다르기 때문에(대조군 평균과 발현량의 상관계수 0.78), 약물 종류보다 **유전자 고유의 baseline** 이 예측에 가장 중요했습니다. 그다음으로는 대조군에서의 변동성(표준편차)과 샘플의 시퀀싱 품질(검출 유전자 수, 시퀀싱 깊이)이 중요했습니다. 실제로 비코딩 유전자는 평균 발현량이 1.69로 단백질 코딩 유전자(2.45)보다 낮았고, 하한값에 몰린 비율도 59%로 높았습니다(코딩 유전자 34%).

오차가 어디서 커지는지 보기 위해 테스트 샘플을 검출 유전자 수 기준 4구간으로 나눠 RMSE를 계산했습니다.

| 샘플 품질 | RMSE |
|---|---|
| Q1 (낮음) | 1.03 |
| Q2 | 0.69 |
| Q3 | 0.39 |
| Q4 (높음) | 0.30 |

시퀀싱이 잘 안 된 샘플일수록 오차가 컸습니다. 남은 오차의 상당 부분은 모델이 아니라 측정 노이즈에서 온다고 볼 수 있습니다.

## 개선할 점
- 유전자 300개만 사용했고 유전자의 기능 정보(GO, Pathway)는 쓰지 않았습니다. 기능 정보를 피처로 추가할 수 있습니다.
- 약물의 화학 구조 정보가 없어 약물은 이름(원-핫)으로만 구분했습니다. 분자 지문(Morgan fingerprint) 같은 표현을 추가할 수 있습니다.
- train/test를 행 단위로 무작위 분할해서 같은 유전자와 같은 약물이 양쪽에 모두 있습니다. 약물 단위 또는 유전자 단위로 hold-out 평가를 하면 새로운 약물·유전자에 대한 성능을 더 엄격하게 확인할 수 있습니다.
- 하이퍼파라미터 탐색이나 모델 앙상블은 하지 않았습니다.

## 출처
- GEO GSE214965, LN229 DRUG-seq 데이터 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214965
- 원본 파일 3개(샘플 정보, 원시 read count, 정규화 발현량)를 `raw_data/`에 그대로 포함했습니다. 유전자 300개는 정규화 발현량 표(12,738개 유전자)에서 시드 22로 무작위 추출했고, DMSO 대조군 샘플 8개는 baseline 계산에만 사용하고 행에서는 제외했습니다.
