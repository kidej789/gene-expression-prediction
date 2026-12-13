# 약물 처리 뇌종양 세포의 유전자 발현량 예측

LN229 뇌종양 세포주에 약물을 처리했을 때 **유전자 발현량(log2 정규화 값)** 을 표형 피처 10개로 예측하는 Tabular 회귀 문제입니다.
(데이터: GEO [GSE214965](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214965) DRUG-seq)

- 평가지표: **RMSE** (작을수록 좋음) · 통과 기준: RMSE 0.75 · 결과: **Test RMSE 0.67**
- 한 행 = (약물 처리 샘플, 유전자) 1쌍 / train 31,920행, test 13,680행
- 피처 10개: `drug`, `drug_type`, `timepoint_h`, `library`, `log_count_sum`, `genes_detected`, `gene_dmso_mean`, `gene_dmso_std`, `gene_dmso_detect_rate`, `gene_is_noncoding`
- 정답(target): `expression`

## 실행 방법 (Google Colab)
1. Colab에서 `solution.ipynb` 를 엽니다.
   `https://colab.research.google.com/github/<본인_깃허브_아이디>/gene-expression-prediction/blob/main/solution.ipynb`
2. 노트북 첫 코드 셀의 `GITHUB_ID = '본인_깃허브_아이디'` 부분을 본인 GitHub 아이디로 바꿉니다. (저장소 이름을 `gene-expression-prediction` 이 아닌 다른 이름으로 만들었다면 그 아래 `git clone` 줄의 저장소 이름도 같이 수정)
3. **런타임 → 모두 실행** 을 누릅니다.
   - 첫 셀이 저장소를 자동으로 내려받고(`data/` 폴더 포함), 이후 셀은 `data/` 폴더의 CSV를 읽습니다.
   - 별도 파일 업로드나 패키지 설치가 필요 없습니다. (Colab 기본 패키지만 사용, 실행 시간 약 1분)
4. 실행이 끝나면 `sample_submission.csv` (index, expression 예측값) 가 현재 폴더에 저장되고, 마지막 셀에서 `TEST RMSE` 가 출력됩니다.

## 폴더 구조
```
├── solution.ipynb              # 메인 노트북 (불러오기 → 정답 분리 → 전처리 → 모델 비교 → 학습 → 제출 → 점수 확인)
├── build_dataset.py            # 원본 GEO 데이터 -> data/ 생성 코드 (재현용, 선택 실행)
├── requirements.txt
├── data/
│   ├── train.csv               # 학습 데이터 (정답 포함)
│   ├── test.csv                # 테스트 데이터 (정답 없음)
│   ├── sample_submission.csv   # 제출 양식
│   └── solution/solution.csv   # 채점용 정답 (점수 확인용)
└── raw_data/                   # GEO 원본 파일 (GSE214965_*.txt.gz 3개)
```

## (선택) 데이터 재생성
```bash
python build_dataset.py   # raw_data/ 를 읽어 data/ 의 CSV 4개를 동일하게 재생성
```
