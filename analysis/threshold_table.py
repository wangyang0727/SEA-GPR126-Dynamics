"""Build Supplementary Table 2 from the independently checked endpoint summary."""
from common import O,R,np,pd
def write_table():
    d=pd.read_csv(O/'F1_F5_F6_thresholds.csv')
    keys=['ratio','speed','eps']
    names=[r'Ratio $\eta$',r'Speed $\lambda$',r'Slopes $\epsilon$']
    rows=[]
    assert len(d)==27
    def fmt(x):
        return f'{x:.3f}' if np.isfinite(x) else r'\textemdash'
    for key,name in zip(keys,names):
        if rows:rows.append(r'\midrule')
        for cnt,(s,b) in enumerate(d[d.family==key].groupby('setting',sort=False)):
            b=b.set_index('target_nM').loc[[.5,1.,2.]]
            assert len(b)==3 and b.index.is_unique
            fields=[name if cnt==0 else '',f'{s:g}',fmt(b.at[1.,'force_inf_pN'])]
            for kind in ['force_30s_pN','time_at10_s']:
                fields+=[fmt(x) for x in b[kind]]
            rows.append(' & '.join(fields)+r' \\')
    rows.append(r'\bottomrule')
    dest=R/'sections'
    dest.mkdir(exist_ok=True)
    (dest/'table_thresholds.tex').write_text('\n'.join(rows)+'\n',encoding='utf-8',newline='\n')
if __name__=='__main__':
    write_table()
