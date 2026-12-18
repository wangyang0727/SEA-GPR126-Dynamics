"""Compare a standalone re-run with the reviewed output using numerical tolerances."""
import sys,json,csv,math
from pathlib import Path
if len(sys.argv)!=3:raise SystemExit('python -B compare_runs.py results recheck')
d1,d2=map(Path,sys.argv[1:])
files=['windows','force_scan','window_contours','pulse_order','baselines','matched_at_10pN','probe_prediction','speed_scan']
def same(a,b,loc):
    if isinstance(a,dict):
        if a.keys()!=b.keys():raise RuntimeError('Key mismatch: '+loc)
        for k in a:same(a[k],b[k],loc+'.'+k)
    elif isinstance(a,list):
        if len(a)!=len(b):raise RuntimeError('Row count mismatch: '+loc)
        for i,(v,z) in enumerate(zip(a,b)):same(v,z,loc+'.'+str(i))
    elif a!=b:
        try:
            if math.isclose(float(a),float(b),abs_tol=1e-8,rel_tol=1e-8):return
        except ValueError:pass
        raise RuntimeError(f'Numeric or string mismatch at {loc}: {a} and {b}')
def rows(d,k):
    with (d/(k+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.reader(f))
def read(d):
    v=json.loads((d/'checks.json').read_text(encoding='utf-8'))
    for k in ['versions','reviewed_pdfs','pdf_hashes_recorded']:v.pop(k,None)
    return v
for k in files:same(rows(d1,k),rows(d2,k),k)
same(read(d1),read(d2),'checks')
print('Compared',len(files),'tables and the numerical checks. All matched.')
