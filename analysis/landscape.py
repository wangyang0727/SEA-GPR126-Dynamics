"""Evaluate the supplied projected profile. No MD trajectory replay occurs here."""
from common import read,verified,dump,out,RT,CE,KT,I,np,pd
from scipy.optimize import brentq
from scipy.signal import savgol_filter
RAW=read('01_pmf_1d.csv')
X,G=RAW.values.T
assert len(X)==200 and np.max(np.abs(np.diff(X)-.053))<1e-12
h=float(np.median(np.diff(X)))
def grid(lo=2.,hi=8.5,sub=1,support=(.5,10.5),slope=0.,bow=0.):
    """Piecewise-linear G, quadrature includes boundaries exactly once per interval.
    Mass of an internal end point is split according to adjacent trapezoids.
    """
    u,v=support
    assert X.min()<=u<lo<hi<v<=X.max()
    base=np.unique(np.r_[u,X[(X>u)&(X<v)],lo,hi,v])
    xx=np.r_[np.linspace(base[:-1],base[1:],sub,endpoint=False).T.ravel(),v] if sub>1 else base
    gg=np.interp(xx,X,G)+slope*(xx-.5)+bow*np.sin(np.pi*(xx-.5)/10)
    weights=np.zeros((len(xx),3))
    for j,(l,r) in enumerate([(u,lo),(lo,hi),(hi,v)]):
        sel=(xx>=l)&(xx<=r);xs=xx[sel]
        weights[sel,j]=(np.diff(xs,prepend=xs[0])+np.diff(xs,append=xs[-1]))/2
    assert np.allclose(weights.sum(0),[lo-u,hi-lo,v-hi])
    return xx,gg,weights

def at(z,f):
    x,g,d=z
    v=(CE*x*f-g)/RT
    rho=np.exp(v-v.max())
    w=d*rho[:,None];z=w.sum(0);p=z/z.sum()
    means=(x@w)/z
    a=z[2]/(z[0]+z[2])
    width=KT/(means[2]-means[0])
    mass=w.sum(1)/z.sum()
    mx=mass@x
    # Sharp supremum over all [0,1] labels with no explicit force dependence.
    slope=(mass@np.abs(x-mx))/(2*KT)
    assert abs(slope-mass@np.maximum(x-mx,0)/KT)<1e-12
    assert abs(p.sum()-1)<1e-12
    return dict(force_pN=f,short=p[0],middle=p[1],long=p[2],conditional=a,
        cond_slope_per_pN=a*(1-a)/width,width_pN=width,mean_nm=mx,
        short_mean_nm=means[0],long_mean_nm=means[2],full_slope_bound_per_pN=slope,
        bound_range_per_pN=(x[-1]-x[0])/(4*KT),
        full_long_slope_per_pN=p[2]*(means[2]-mx)/KT),mass
def envelope(z,f,check=True):
    # Rank the upper tail of extension within each conditioning stratum and globally.
    p,mass=at(z,f);x,_,d=z
    r=p['conditional'];w=p['middle'];pM=mass*d[:,1]/d.sum(1)/w
    def top(prob):
        prev=np.r_[0.,np.cumsum(prob[::-1])[:-1]]
        highest=np.clip(r-prev,0,prob[::-1])[::-1]
        return (highest@(x-prob@x))/KT
    B=top(mass);BM=top(pM)
    width=np.ptp(x[pM>0]);D=p['long_mean_nm']-p['short_mean_nm']
    gmin=w*r*(1-r)*(D-width)/KT
    if check:
        assert abs(B-((1-w)*p['cond_slope_per_pN']+w*BM))<1e-10
        assert gmin>=-1e-12 and B+gmin<=p['cond_slope_per_pN']+1e-9
    return dict(matched_mean_bound=B,middle_bound=BM,minimum_gap=gmin)
def anchored(z,f):
    # Most force-responsive fixed [0,1] label matching r(f) at the anchor.
    p,mass=at(z,f);x,_,d=z
    first=np.r_[0.,np.cumsum(mass[::-1])[:-1]]
    largest=np.clip(p['conditional']-first,0,mass[::-1])[::-1]
    H=largest/mass
    assert abs(H@mass-p['conditional'])<1e-12
    assert abs((x-p['mean_nm'])@(H*mass)/KT-envelope(z,f)['matched_mean_bound'])<1e-12
    return H
def half_bound(z,f):
    x,g,d=z
    p,mass=at(z,f)
    assert abs(p['conditional']-.5)<1e-9
    # Convex dual of maximization over [0,1] labels at a fixed mean of one half.
    median=x[np.searchsorted(np.cumsum(mass),.5)]
    q=mass[:,None]*d/d.sum(1)[:,None]
    mid=q[:,1]/p['middle']; a,b=x[mid>0][[0,-1]]
    assert a-1e-8<=median<=b+1e-8
    mad=mid@np.abs(x-median)
    exact=mass@np.abs(x-median)/(2*KT)
    r=p['cond_slope_per_pN']
    delta=p['long_mean_nm']-p['short_mean_nm']
    lower=p['middle']*(delta-(b-a))/(4*KT)
    assert np.isclose(exact,(1-p['middle'])*r+p['middle']*mad/(2*KT))
    assert 0<=lower<=r-exact+1e-10 and exact<=p['full_slope_bound_per_pN']+1e-10
    return dict(median_nm=median,middle_absdev_nm=mad,half_bound_per_pN=exact,
                half_gap_per_pN=r-exact,half_gap_guaranteed_per_pN=lower,
                half_enrichment=r/exact)
def mid(z):
    def fun(f):return at(z,f)[0]['conditional']-.5
    return brentq(fun,5,70,xtol=1e-12)
def pair(z,f,span):
    hi,mH=at(z,f+span/2);lo,mL=at(z,f-span/2)
    tv=np.sum(abs(mH-mL))*.5
    assert np.isclose(np.maximum(mH-mL,0).sum(),tv)
    return dict(span_pN=span,conditional_change=hi['conditional']-lo['conditional'],
        max_unconditional_change=tv,long_weight_change=hi['long']-lo['long'])
def analyze():
    info={}
    smooth=np.convolve(G,np.ones(7)/7,'same')
    rgrad=np.gradient(G,h)/RT; grad=np.gradient(smooth,h)/RT
    sg=savgol_filter(G,9,3,deriv=1,delta=h)/RT
    valid=(X>=.5)&(X<=10.5);assert sum(valid)==188
    lo,hi=np.flatnonzero(valid)[[0,-1]];assert lo>=4 and hi<=len(X)-5
    y=G-np.interp(.5,X,G)
    out('F3_profile',dict(xi_nm=X[valid],relative_G_kJ_mol=y[valid],
            raw_signed_kBT_nm=rgrad[valid],smooth_signed_kBT_nm=grad[valid],
            smooth_abs_kBT_nm=np.abs(grad[valid]),SG9_signed_kBT_nm=sg[valid]))
    info['pmf']=dict(bins=len(X),displayed=sum(valid),spacing_nm=h,
        negative_steps_full=int(sum(np.diff(G)<0)),negative_steps_display=int(sum(np.diff(y[valid])<0)),
        negative_grad_display=int(sum(rgrad[valid]<0)),
        energy_rises_kJ_mol={str(xx):np.interp(xx,X,y) for xx in (1.5,2,4.5,9.7,10.5)})
    for key,q in dict(raw=rgrad,box7=grad,SG9=sg).items():
        p=np.argmax(np.where(valid,abs(q),-np.inf))
        info['pmf'][key]=dict(max_abs_kBT_nm=abs(q[p]),xi_nm=X[p],force_pN=KT*abs(q[p]))
    bs=read('02_pmf_bootstrap_200.csv')
    assert [c for c in bs if c.startswith('rep')]==[f'rep{i}' for i in range(200)]
    x=bs.iloc[:,0].to_numpy()
    v=bs[[f'rep{i}' for i in range(200)]].to_numpy()
    assert v.shape==(12,200) and np.unique(v,axis=1).shape[1]==200
    s=np.abs(np.diff(v,axis=0)/np.diff(x)[:,None]/RT)
    sig=s.std(1,ddof=1)
    cors=np.array([np.corrcoef(a,b)[0,1] for a,b in zip(v,v[1:])])
    c=np.diff(np.interp(x,X,y))/np.diff(x)/RT
    tb=out('F3_paired_secants',dict(lo_nm=x[:-1],hi_nm=x[1:],mid_nm=(x[1:]+x[:-1])/2,
        boot_abs_mean_kBT_nm=s.mean(1),boot_abs_sd_kBT_nm=sig,
        profile_signed_secant_kBT_nm=c,endpoint_correlation=cors,
        sd_assuming_independence=np.sqrt(v.var(1,ddof=1)[1:]+v.var(1,ddof=1)[:-1])/np.diff(x)/RT))
    info['secant']=tb.iloc[np.argmax(s.mean(1))].to_dict()
    info['secant']['correlation_range']=[cors.min(),cors.max()]
    info['secant']['max_relative_SD_change_150_200']=np.max(np.abs(s[:,:150].std(1,ddof=1)/sig-1))
    info['secant']['mean_minus_profile_range']=[np.min(v.mean(1)-np.interp(x,X,y)),np.max(v.mean(1)-np.interp(x,X,y))]
    block=read('03_pmf_blocks.csv')
    xx=block.iloc[:,0].to_numpy()
    yy=block.iloc[:,1:].to_numpy()
    assert np.all(yy[xx<4.8]==0) and yy.shape[1]==4
    ix=(xx>=4.8)&(xx<=10.5);xx=xx[ix];yy=yy[ix]
    dev=yy-yy[np.argmin(abs(xx-9.7))]-(np.interp(xx,X,y)-np.interp(9.7,X,y))[:,None]
    out('S3_block_differences',pd.DataFrame(np.c_[xx,dev],columns=['xi_nm','b1','b2','b3','b4']))
    inv=read('04_window_table.csv');neigh=read('05_overlap_adjacent.csv')
    assert len(inv)==114 and len(neigh)==113
    assert np.allclose(inv.centre_nm.iloc[:-1],neigh.centre_left_nm)
    assert np.allclose(inv.centre_nm.iloc[1:],neigh.centre_right_nm)
    assert np.allclose(inv.overlap_right[:-1],neigh.overlap,atol=.001)
    late=read('11_folded_time_dependence.csv')
    series=read('12_three_batch_verdict.csv')
    info['diagnostics']=dict(duration_ns=inv.sampling_ns.sum(),n_22ns=int(sum(inv.sampling_ns==22)),
        min_overlap=neigh.overlap.min(),median_overlap=neigh.overlap.median(),centres_above_halfbox=inv.loc[inv.centre_nm>11,'centre_nm'].tolist(),
        min_neff=inv.nsmallest(3,'N_eff')[['centre_nm','N_eff']].values.tolist(),max_abs_block_kJ_mol=np.max(abs(dev),axis=0),
        late_missing=int(late.iloc[:,2].isna().sum()),checkpoint_change=series.iloc[0,1]-series.iloc[-1,1],
        last_increment=series.iloc[-1,2],final_vs_full=series.iloc[-1,1]-np.interp(4.5,X,y))
    sm=read('11b_smd_per_trajectory.csv')
    assert len(sm)==30 and (sm.groupby('model').size().values==10).all() and not sm.duplicated(['model','rep']).any()
    info['smd']=dict(smoothed_quantiles=sm.F_peak_smoothed_pN.quantile([0,.25,.5,.75,1]).tolist(),raw_median=sm.F_peak_raw_pN.median(),
        group_medians=sm.groupby('model').F_peak_smoothed_pN.median().to_list(),
        cutoff_ns=[sm.t_end_ps.min()/1000,sm.t_end_ps.max()/1000])
    z=grid();f=mid(z);v,mass=at(z,f)
    for c0 in (10.,-50.,700.):
        u=(z[0],z[1]+c0,z[2])
        assert abs(mid(u)-f)<1e-9 and np.max(abs(at(u,f)[1]-mass))<1e-12
    # At specified mean response q the maximizing observable fills the longest
    # extension bins first. At a median this gives a sharper half-response bound.
    xx=z[0]
    uq=np.linspace(0,1,201)
    def max_slope(q):
        w=np.minimum(mass[::-1],np.maximum(0.,q-(np.cumsum(mass[::-1])-mass[::-1])))[::-1]
        assert abs(w.sum()-q)<1e-10
        return w@(xx-v['mean_nm'])/KT
    slopes=np.array([max_slope(q) for q in uq])
    out('S5_occupancy_bound',dict(response=uq,upper_limit_per_pN=slopes,lower_limit_per_pN=-slopes[::-1]))
    v['half_response_bound_per_pN']=max_slope(.5)
    v['half_response_width_limit_pN']=.25/max_slope(.5)
    v.update(half_bound(z,f))
    assert abs(v['half_bound_per_pN']-max_slope(.5))<1e-10
    v['fold_above_bound']=v['cond_slope_per_pN']/v['full_slope_bound_per_pN']
    v['general_inverse_log_slope_at_half_pN']=.25/v['full_slope_bound_per_pN']
    info['midpoint']=v;info['one_pN']=pair(z,f,1.)
    H=anchored(z,f)
    q=out('F4_tilt',[dict(**at(z,ff)[0],**envelope(z,ff),extremal_anchor_label=H@at(z,ff)[1]) for ff in sorted(np.r_[np.linspace(34,43,361),f])])
    assert np.all((q.conditional-q.extremal_anchor_label)*(q.force_pN-f)>=-1e-12)
    info['anchored_example']=[dict(**at(z,F)[0],extremal=H@at(z,F)[1]) for F in [f-.5,f+.5]]
    out('F4_spacing',[pair(z,f,s) for s in np.linspace(0,6,301)])
    out('F4_midpoint_density',dict(xi_nm=z[0],mass=mass,probability_density_per_nm=mass/z[2].sum(1),
        bound_integrand_per_pN_nm=np.maximum(z[0]-v['mean_nm'],0)*mass/z[2].sum(1)/KT))
    sens=[]
    # The bow is a deterministic perturbation to test shape dependence, not an error bar.
    for label,a,b in [('narrow',1.5,9),('reference',2,8.5),('broad',2.5,8)]:
        for sub in [1,5,20]:
            for tilt,bow in ([(0.,0.),(1.,0.),(-1.,0.),(0.,5.),(0.,-5.)] if sub==1 else [(0.,0.)]):
                gr=grid(a,b,sub,slope=tilt,bow=bow)
                f0=mid(gr);p,w=at(gr,f0)
                p2=pair(gr,f0,1.)
                sens.append(dict(partition=label,Smax=a,Lmin=b,subdivision=sub,tilt_kJ_mol_nm=tilt,bow_kJ_mol=bow,
                             **p,**half_bound(gr,f0),ratio=p['cond_slope_per_pN']/p['full_slope_bound_per_pN'],**p2))
                if tilt:assert abs(f0-mid(grid(a,b))-tilt/CE)<1e-9
    ss=out('S5_tilt_sensitivity',sens)
    info['sensitivity_ratios']=[ss.ratio.min(),ss.ratio.max()]
    sup=[]
    # Boundaries are numerical choices, not experimentally assigned states.
    for left in [.5,.75,1.]:
        for right in np.arange(9.,10.51,.25):
            d=grid(support=(left,right));b=mid(d)
            p,mz=at(d,b)
            sup.append(dict(left_nm=left,right_nm=right,**p,**half_bound(d,b),ratio=p['cond_slope_per_pN']/p['full_slope_bound_per_pN']))
    t=out('S5_support_controls',sup)
    info['support_sensitivity']={c:[t[c].min(),t[c].max()] for c in ['force_pN','middle','ratio','half_enrichment']}
    # Random ordered distributions exercise the median-bound identity independently of the PMF.
    gen=np.random.default_rng(8163)
    for k in range(1000):
        xx=np.sort(gen.normal(3,5,16))
        A,B=gen.choice(np.arange(1,16),2,replace=False)
        A,B=min(A,B),max(A,B)
        pr=gen.uniform(.001,.999)
        probs=np.concatenate([gen.dirichlet(np.full(n,.7))*a for n,a in [(A,(1-pr)*.5),(B-A,pr),(16-B,(1-pr)*.5)]])
        region=np.zeros((len(xx),3))
        region[:A,0]=1;region[A:B,1]=1;region[B:,2]=1
        z0=(xx,-RT*np.log(probs),region)
        chk=half_bound(z0,0.)
        _=envelope(z0,gen.uniform(-2,2))
        ranked=np.minimum(probs[::-1],np.maximum(0.,.5-(np.cumsum(probs[::-1])-probs[::-1])))[::-1]
        assert abs(ranked@(xx-probs@xx)/KT-chk['half_bound_per_pN'])<1e-9
    info['random_median_checks']=1000
    # Direct finite difference of the restricted derivative and of the maximizing
    # fixed structural label (the step position is held fixed during differentiation).
    df=.0001
    hi,mhi=at(z,f+df);lo,mlo=at(z,f-df)
    assert abs((hi['conditional']-lo['conditional'])/(2*df)-v['cond_slope_per_pN'])<1e-8
    assert abs((mhi-mlo)@(z[0]>v['mean_nm'])/(2*df)-v['full_slope_bound_per_pN'])<1e-8
    # Finite-support analytic bound for every possible PMF.
    assert v['full_slope_bound_per_pN']<v['cond_slope_per_pN']<v['bound_range_per_pN']
    info['conditional_mean_separation_nm']=4*KT*v['cond_slope_per_pN']
    print('Profile diagnostics and tilt identities passed.');return info
if __name__=='__main__':
    verified();dump('landscape_summary',analyze())
