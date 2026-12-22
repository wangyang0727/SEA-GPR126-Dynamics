"""Two consistency diagnostics for the archived SEA restraint records.

The PMF is needed only for the first diagnostic. The second uses adjacent moments
at a common, known spring constant. Rejection of rounded moment pairs is not a
significance test. Run this module in either analysis/ or the workstation pack.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import PchipInterpolator
from scipy.special import logsumexp, ndtr

ROOT = Path(__file__).resolve().parent
RT = .008314462618*310.
K = 1000.0
OMEGA = (.5, 10.5)
INTERIOR = (.8, 10.2)

def check_records(windows, profile):
    required = ['window','centre_nm','mean_xi_nm','sd_nm']
    if not set(required) <= set(windows) or not {'xi_nm','G_kJ_mol'} <= set(profile):
        raise ValueError('Required headers or units unavailable. Inspect the supplied reference CSVs.')
    if windows.window.isna().any() or windows.window.duplicated().any():
        raise ValueError('Missing or repeated window identifier')
    values=windows[required[1:]].to_numpy(dtype=float)
    x,g=profile[['xi_nm','G_kJ_mol']].to_numpy(dtype=float).T
    if not np.isfinite(values).all() or not np.isfinite(x).all() or not np.isfinite(g).all():
        raise ValueError('Nonfinite data')
    if len(x)!=200 or not np.allclose(x,.3265+.053*np.arange(200),atol=5e-6,rtol=0):
        raise ValueError('Require original equal-spaced energy grid, in kJ/mol')
    if len(windows)<3 or np.any(np.diff(values[:,0])<=0) or np.any(values[:,2]<=0):
        raise ValueError('Need ascending distinct centres and positive within-window standard deviations')
    if np.count_nonzero((values[:,0]>=INTERIOR[0]) & (values[:,0]<=INTERIOR[1]))<3:
        raise ValueError('Insufficient centres in the declared comparison interval')
    return x,g,values.T

def weights(c,x,g,width):
    v=np.log(width)-(g+.5*K*(x-c[:,None])**2)/RT
    lz=logsumexp(v,axis=1)
    w=np.exp(v-lz[:,None])
    mu=w@x
    sd=np.sqrt((w*(x-mu[:,None])**2).sum(1))
    return mu, sd, -RT*(lz-lz[0]), w

def projection(windows,x,g,c,m,s):
    valid=(c>=INTERIOR[0])&(c<=INTERIOR[1])
    c,m,s=[v[valid] for v in (c,m,s)]
    data=windows.loc[valid,['window','centre_nm','mean_xi_nm','sd_nm']].copy().reset_index(drop=True)
    cap=(x>=OMEGA[0])&(x<=OMEGA[1])
    u=x[cap]
    mu,sd,A,_=weights(c,u,g[cap],np.full(len(u),x[1]-x[0]))
    data['predicted_mean_nm']=mu
    data['predicted_sd_nm']=sd
    data['residual_pm']=1000*(mu-m)
    data['restrained_free_energy_kJ_mol']=A
    def integral(y):
        return cumulative_trapezoid(K*(c-y),c,initial=0.)
    data['integral_from_observed_kJ_mol']=integral(m)
    data['integral_from_profile_kJ_mol']=integral(mu)
    data['integrated_residual_kJ_mol']=integral(m)-integral(mu)
    data['quadrature_error_kJ_mol']=integral(mu)-A
    nodes=np.r_[OMEGA[0],u,OMEGA[1]]
    z=np.r_[np.linspace(nodes[:-1],nodes[1:],20,endpoint=False).T.ravel(),OMEGA[1]]
    dz=(np.diff(z,prepend=z[0])+np.diff(z,append=z[-1]))*.5
    for name,values in [('linear',np.interp(z,x,g)),('pchip',PchipInterpolator(x,g)(z))]:
        pred=weights(c,z,values,dz)[0]
        data[name+'_residual_pm']=1000*(pred-m)
        data[name+'_integrated_kJ_mol']=integral(m)-integral(pred)
    return data

def bound(d,s1,s2):
    r=abs(d)/np.sqrt(2*(s1**2+s2**2)+d**2)
    return 4*r*np.arctanh(r)

def moment_pairs(windows,c,m,s):
    d=np.diff(m);dc=np.diff(c)
    s1,s2=s[:-1],s[1:]
    low=bound(d,s1,s2);j=K*dc*d/RT
    # Worst cases for independent 0.00005 nm rounding of each mean and SD.
    round_lo=bound(np.maximum(abs(d)-.0001,0.),s1+.00005,s2+.00005)-K*dc*(d+.0001)/RT
    table=pd.DataFrame(dict(window_left=windows.window.to_numpy()[:-1],window_right=windows.window.to_numpy()[1:],
        centre_left_nm=c[:-1],centre_right_nm=c[1:],spacing_nm=dc,delta_mean_nm=d,sd_left_nm=s1,sd_right_nm=s2,
        J_from_tilt=j,J_moment_floor=low,excess=low-j,flag=low>j,
        lower_excess_after_rounding=round_lo,rounding_robust=round_lo>0,
        common_width_gaussian_overlap=2*ndtr(-abs(d)/np.sqrt(2*(s1**2+s2**2)))))
    for factor in [1.05,1.10,1.20,1.30]:
        table['flag_sd_x'+str(round(100*factor))]=bound(d,s1*factor,s2*factor)>j
    return table

def calculate(windows,profile):
    x,g,(c,m,s)=check_records(windows,profile)
    z=projection(windows,x,g,c,m,s)
    cells=moment_pairs(windows,c,m,s)
    worst=z.loc[z.residual_pm.abs().idxmax()]
    a=cells.loc[cells.excess.idxmax()]
    report={'scope':'Nominal common K=1000 kJ/(mol nm^2), T=310 K. Descriptive checks on supplied moments.',
            'profile_comparison':dict(centres=len(z),min_nm=float(z.centre_nm.min()),max_nm=float(z.centre_nm.max()),
                median_abs_pm=float(z.residual_pm.abs().median()),peak_nm=float(worst.centre_nm),
                peak_pm=float(worst.residual_pm),linear_here_pm=float(worst.linear_residual_pm),
                pchip_here_pm=float(worst.pchip_residual_pm),
                largest_integrated_abs_kJ_mol=float(z.integrated_residual_kJ_mol.abs().max()),
                terminal_integrated_kJ_mol=float(z.integrated_residual_kJ_mol.iloc[-1]),
                max_quadrature_error_kJ_mol=float(z.quadrature_error_kJ_mol.abs().max())),
            'pair_screen':dict(edges=len(cells),flags=int(cells.flag.sum()),robust_to_rounding=int(cells.rounding_robust.sum()),
                by_spacing={str(round(h,5)):dict(n=len(p),flagged=int(p.flag.sum())) for h,p in cells.groupby(cells.spacing_nm.round(5))},
                largest_excess=[float(a.centre_left_nm),float(a.centre_right_nm),float(a.excess)],
                flags_sd_inflation={str(k):int(cells['flag_sd_x'+str(k)].sum()) for k in [105,110,120,130]})}
    return z,cells,report

def export(z,cells,report,dest):
    dest.mkdir(exist_ok=True,parents=True)
    for name,df in [('S4_restrained_means',z),('S4_moment_check',cells)]:
        df.to_csv(dest/(name+'.csv'),index=False,float_format='%.12g')
    (dest/'window_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def main():
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument('--windows',type=Path)
    q.add_argument('--profile',type=Path)
    q.add_argument('--out',type=Path)
    a=q.parse_args()
    if any((a.windows,a.profile,a.out)):
        if not all((a.windows,a.profile,a.out)):
            q.error('Please supply --windows, --profile and --out together')
        if a.out.exists() and any(a.out.iterdir()):q.error('Use a fresh output directory')
        z,edges,meta=calculate(pd.read_csv(a.windows),pd.read_csv(a.profile))
        export(z,edges,meta,a.out)
    else:
        if not (ROOT/'inputs'/'manifest.csv').is_file():
            q.error('Supply all three arguments in the workstation version')
        from common import read,verified,O
        verified()
        z,edges,meta=calculate(read('04_window_table.csv'),read('01_pmf_1d.csv'))
        ov=read('05_overlap_adjacent.csv')
        cols=['centre_left_nm','centre_right_nm']
        if not np.allclose(edges[cols],ov[cols],rtol=0,atol=1e-7):raise ValueError('Pair map mismatch')
        edges['reported_overlap']=ov.overlap
        meta['pair_screen']['maximum_overlap_difference']=float((edges.reported_overlap-edges.common_width_gaussian_overlap).abs().max())
        export(z,edges,meta,O)
    print('Interior windows',len(z),'adjacent pairs',len(edges),'requires review',int(edges.flag.sum()))
if __name__=='__main__':
    main()
