"""Shared input verification and plain CSV export, Python 3.12."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parents[1]
I=R/'analysis'/'inputs'
O=R/'source_data'
O.mkdir(exist_ok=True)
KBT=1.380649e-2*310
RT=.008314462618*310
CE=.602214076
KT=RT/CE
assert abs(KT-KBT)<1e-8
def read(fn):
    return pd.read_csv(I/fn)
def out(name,df):
    if not isinstance(df,pd.DataFrame): df=pd.DataFrame(df)
    df.to_csv(O/(name+'.csv'),index=False,float_format='%.12g')
    return df
def dump(name,res):
    (O/(name+'.json')).write_text(json.dumps(res,indent=2,ensure_ascii=False,allow_nan=False,default=lambda x:x.tolist())+'\n',encoding='utf8')
def verified():
    for row in read('manifest.csv').itertuples():
        p=I/row.filename
        assert p.stat().st_size==row.bytes and hashlib.sha256(p.read_bytes()).hexdigest()==row.sha256,row.filename
    return len(read('manifest.csv'))
