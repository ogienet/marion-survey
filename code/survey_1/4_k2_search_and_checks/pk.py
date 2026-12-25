import pandas as pd
d=pd.read_parquet('/home/claude/marion/known/epic_info.parquet'); print(d.shape); print(d.head(3).T.to_string()[:1500])
e=pd.read_parquet('/home/claude/marion/known/eb_lists.parquet'); print(e.shape); print(e.groupby('source').size().to_string()); print(e.head(2).T.to_string())
