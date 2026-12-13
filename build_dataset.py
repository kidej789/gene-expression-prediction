"""
원본 GEO 데이터(GSE214965, LN229 DRUG-seq) -> data/ 폴더의 CSV 4개 생성 (재현용, 선택 실행)

실행:  python build_dataset.py
입력:  raw_data/GSE214965_*.txt.gz  (metadata, rawcounts, normalizedcounts)
출력:  data/train.csv, data/test.csv, data/sample_submission.csv, data/solution/solution.csv
"""
import glob, os, re
import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split

SEED = 22          # 유전자 300개를 뽑는 난수 시드
N_GENES = 300      # 사용할 유전자 수
os.makedirs('data/solution', exist_ok=True)

def find(key):
    """raw_data 폴더에서 파일 이름에 key가 들어간 gz 파일을 찾는다 (.txt.gz / _txt.gz 모두 허용)."""
    return glob.glob(f'raw_data/*{key}*')[0]

# 1) 원본 읽기: 샘플 정보 / 정규화 발현량(log2) / 원시 read count
meta = pd.read_csv(find('sample_metadata'), sep='\t')
norm = pd.read_csv(find('normalizedcounts'), sep='\t', index_col=0)
raw  = pd.read_csv(find('rawcounts'), sep='\t', index_col=0).loc[norm.index, norm.columns]

# 2) 유전자별 대조군(DMSO) 통계: "약물을 안 넣었을 때 이 유전자의 기본값"
#    DMSO 8개 샘플의 평균 / 표준편차 / 실제로 검출된(read>0) 비율
dmso = meta.loc[meta.drug == 'DMSO', 'sample_column_name']
gene_stat = pd.DataFrame({
    'gene_dmso_mean': norm[dmso].mean(axis=1),
    'gene_dmso_std': norm[dmso].std(axis=1),
    'gene_dmso_detect_rate': (raw[dmso] > 0).mean(axis=1),
})
# 비코딩 RNA 유전자 이름 패턴(-AS1, LINC..., MIR..., LOC..., 클론 이름 등)이면 1
nc = re.compile(r'(-AS\d*$|^LINC\d|-IT\d*$|-OT\d*$|^MIR\d|^SNOR|-DT$|^LOC\d|^[A-Z]{1,3}\d{5,}\.\d|^RP\d+-)')
gene_stat['gene_is_noncoding'] = [int(bool(nc.search(g))) for g in gene_stat.index]

# 3) 약물 처리 샘플만 사용 (DMSO 대조군 8개는 baseline 계산에만 쓰고 행으로는 제외 -> 152개)
s = meta[meta.drug != 'DMSO'].copy()
s['timepoint_h'] = s['timepoint'].str.replace('h', '').astype(int)   # '6h' -> 6
s['log_count_sum'] = np.log10(s['count_sum'])                        # 시퀀싱 깊이(log10)

# 4) 유전자 300개를 무작위로 뽑아 (샘플 x 유전자) 1쌍 = 1행 으로 펼친다 -> 152 x 300 = 45,600행
genes = np.random.RandomState(SEED).choice(norm.index, N_GENES, replace=False)
df = pd.DataFrame({
    'gene': np.tile(genes, len(s)),
    'drug': np.repeat(s['drug'].values, N_GENES),
    'drug_type': np.repeat(s['drug_type'].values, N_GENES),
    'timepoint_h': np.repeat(s['timepoint_h'].values, N_GENES),
    'library': np.repeat(s['library'].values, N_GENES),
    'log_count_sum': np.repeat(s['log_count_sum'].values, N_GENES),
    'genes_detected': np.repeat(s['genes_detected'].values, N_GENES),
    'expression': norm.loc[genes, s['sample_column_name']].values.T.ravel(),   # 정답
}).join(gene_stat, on='gene')

cols = ['gene', 'drug', 'drug_type', 'timepoint_h', 'library', 'log_count_sum', 'genes_detected',
        'gene_dmso_mean', 'gene_dmso_std', 'gene_dmso_detect_rate', 'gene_is_noncoding', 'expression']
df = df[cols]

# 5) train 70% / test 30% 분할 (행 단위 무작위)
train, test = train_test_split(df, test_size=0.3, random_state=42)
train = train.reset_index(drop=True)
test = test.reset_index(drop=True)

# 6) 저장: test에는 정답(expression)을 빼고 index를 붙인다. 정답은 solution.csv에 따로 보관.
train.to_csv('data/train.csv', index=False)
test.drop(columns='expression').rename_axis('index').reset_index().to_csv('data/test.csv', index=False)
pd.DataFrame({'index': test.index, 'expression': 0.0}).to_csv('data/sample_submission.csv', index=False)
pd.DataFrame({'index': test.index, 'expression': test['expression']}).to_csv('data/solution/solution.csv', index=False)
print('train', train.shape, '| test', test.shape)
