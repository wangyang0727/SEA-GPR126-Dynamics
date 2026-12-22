"""Synthetic signaling predictions for the 0-20 pN receptor scenario.
The molecular simulations do not supply transition rates for this calculation.
"""
from common import np,pd,read,out,dump,verified,KT
from scipy.linalg import expm
from scipy.integrate import solve_ivp,trapezoid
m=np.log(1000.)/20
u0=.001; r0=.5; n=.2; tau0=1/(u0+r0)
TAUS=np.array([.5,.5,1.,10.,2.]); G=10.
L=(6.,60.); H=(12.,20.)
def rates(f,model='both',rho=1.,mult=1.):
    f=np.asarray(f)
    if model=='matched':
        F=(1+rho)*np.minimum(f,10)+(1-rho)*np.maximum(f-10,0)
    elif model=='upper': F=np.minimum(f,10)+rho*np.maximum(f-10,0)
    elif model=='lower': F=10+rho*np.minimum(f-10,0)+np.maximum(f-10,0)
    else: F=f*rho
    u=u0*mult*np.exp(m*F);r=r0*np.exp(-n*f)
    if model=='fixed_r': r=np.zeros_like(f)+r0
    if model=='fixed_u': u=np.zeros_like(f)+u0
    if model=='clock':
        p=u/(u+r);u=p/tau0;r=(1-p)/tau0
    if model=='affine':
        # Same stationary curve, nonconstant but exactly affine relaxation time.
        p=u/(u+r);t=tau0+8*(p-u0*tau0);u=p/t;r=(1-p)/t
    return u,r
def kine(f,model='both',rho=1.,mult=1.):
    u,r=rates(f,model,rho,mult)
    return u/(u+r),1/(u+r)
def matrix(f,model='both',rho=1.,mult=1.,prepared=False):
    p,t=kine(f,model,rho,mult)
    pb=0 if prepared else kine(0,model,rho,mult)[0]
    A=np.zeros((9,9));A[0,0]=-1/t;A[0,6]=(p-pb)/t
    for j,v in enumerate(TAUS,1): A[j,j]=-1/v;A[j,j-1]=1/v
    A[7,0]=1;A[8,4]=1
    return A
def initial():
    z=np.zeros(9);z[6]=1;return z
def area(z,t0=tau0):
    ad=z[7]+z[0]*t0
    ac=G*(z[8]+z[0]*t0+z[1:5]@TAUS[:4])
    assert abs(G*ad-ac)<2e-7
    return ac
def hist(P,model='both',rho=1.,dt=.1,end=160):
    z=initial();t=0.;rows=[];area_at_off=None
    for f,l in [*P,(0.,end-sum([b for a,b in P]))]:
        A=matrix(f,model,rho);E=expm(A*dt);N=round(l/dt)
        assert abs(N*dt-l)<1e-9
        before=z.copy()
        for j in range(N):
            rows.append([t+dt*j,f,*z]);z=E@z
        assert np.max(abs(expm(A*l)@before-z))<1e-8
        t+=l
        if f>0:area_at_off=area(z,kine(0,model,rho)[1])
    assert abs(t-end)<1e-7
    rows.append([end,0.,*z])
    assert abs(area(z,kine(0,model,rho)[1])-area_at_off)<1e-7
    arr=pd.DataFrame(rows,columns=['t_s','force_pN','d','receptor','Gs','AC','c_norm','reporter','one','area_d_s','area_cnorm_s'])
    arr['cAMP_nM']=arr.c_norm*G;arr['area_c_nMs']=arr.area_cnorm_s*G
    return arr,area_at_off
def scalar(P,model='both',rho=1.):
    """Exact area by integrating just the occupancy and its terminal tail."""
    pb,t0=kine(0,model,rho);d=a=0.
    for f,w in P:
        p,t=kine(f,model,rho);q=p-pb;h=-np.expm1(-w/t)
        a+=w*q+t*(d-q)*h
        d=d+(q-d)*h
    return G*(a+t0*d)
def gap(A=L,B=H,model='both'):
    pb,t0=kine(0,model)
    def coeff(x):
        p,t=kine(x[0],model);return p-pb,t-t0,-np.expm1(-x[1]/t)
    a,da,ha=coeff(A);b,db,hb=coeff(B)
    return G*ha*hb*(a*db-b*da)
def dynamic():
    report={'slope_per_pN':m,'xu_nm':m*KT,'xr_nm':n*KT,'tau0_s':tau0}
    h=[];c=[];f=np.linspace(0,20,401)
    for name in ['both','clock','affine','fixed_r','fixed_u']:
        p,t=kine(f,name);u,r=rates(f,name)
        c.append(pd.DataFrame(dict(model=name,f_pN=f,ku_s1=u,kr_s1=r,p_eq=p,tau_s=t)))
        if name in ['clock','affine']:assert np.max(np.abs(p-kine(f)[0]))<1e-14
        a,b=scalar([L,H],name),scalar([H,L],name)
        assert abs(a-b-gap(model=name))<1e-11
        if name!='both': assert abs(a-b)<1e-11
        else:assert a<b
        report[name]=dict(LH_nM_s=a,HL_nM_s=b,difference_nM_s=a-b)
        for order,Q in [('LH',[L,H]),('HL',[H,L])]:
            d,ar=hist(Q,name)
            assert abs(ar-scalar(Q,name))<1e-8
            report[name][order+'_peak_nM']=d.cAMP_nM.max()
            report[name][order+'_area_to_80s_nM_s']=d.loc[np.isclose(d.t_s,80),'area_c_nMs'].iloc[0]
            d['model']=name;d['order']=order
            h.append(d)
    out('F7_traces',pd.concat(h,ignore_index=True))
    out('F7_rate_clocks',pd.concat(c,ignore_index=True))
    times=np.geomspace(.1,180,81);tl,th=np.meshgrid(times,times)
    out('F7_duration_contrasts',dict(tL_s=tl.ravel(),tH_s=th.ravel(),
        difference_nM_s=gap((6,tl.ravel()),(12,th.ravel()))))
    ff=np.arange(.5,20.01,.5);fa,fb=np.meshgrid(ff,ff);da=gap((fa,60.),(fb,20.))
    assert (da[fa<fb]<0).all() and (da[fa>fb]>0).all() and np.max(abs(np.diag(da)))<1e-12
    ua,ra=rates(fa);ub,rb=rates(fb)
    v=G*(-np.expm1(-60*(ua+ra)))*(-np.expm1(-20*(ub+rb)))
    alt=v*((ua-u0)*(r0-rb)-(ub-u0)*(r0-ra))/((ua+ra)*(ub+rb)*(u0+r0))
    assert np.max(abs(alt-da))<1e-12
    out('F7_force_contrasts',dict(f1_pN=fa.ravel(),f2_pN=fb.ravel(),difference_nM_s=da.ravel()))
    extra=[]
    for name in ['both','clock','affine','fixed_r','fixed_u']:
        p0,t0=kine(0,name)
        def block(P):
            p,t=kine(P[0],name); return p-p0,t,-np.expm1(-P[1]/t)
        a,ta,ha=block(L);b,tb,hb=block(H)
        for f3 in np.arange(0.,20.01,.25):
            THIRD=(f3,30.);cc,tc,hc=block(THIRD)
            A=scalar([L,H,THIRD],name);B=scalar([H,L,THIRD],name)
            D=A-B-gap(L,H,name)
            assert abs(D-G*ha*hb*hc*(b-a)*(tc-t0))<1e-10
            extra.append(dict(model=name,f3_pN=f3,t3_s=30.,A_LH3_nM_s=A,A_HL3_nM_s=B,
                           contrast3_nM_s=A-B,contrast2_nM_s=gap(L,H,name),additional_contrast_nM_s=D))
            if f3==10:
                report[name]['added_10pN_30s_contrast_nMs']=D
    out('F7_third_plateau',extra)
    sweep=[]
    for name in ['both','clock','affine']:
        def incr(T):
            P=(10.,T)
            return scalar([L,H,P],name)-scalar([H,L,P],name)-gap(L,H,name)
        for t in np.geomspace(.05,180,121):
            sweep.append(dict(model=name,t3_s=t,f3_pN=10.,extra_contrast_nM_s=incr(t)))
        if name!='clock':
            ratio=incr(10.)/incr(5.)
            tauhat=-5/np.log(ratio-1)
            assert abs(tauhat-kine(10,name)[1])<1e-9
            report[name]['third_level_fit']={'increment_5s_nMs':incr(5.),'increment_10s_nMs':incr(10.),'ratio':ratio,'recovered_tau_s':tauhat}
    out('F7_duration_probe',sweep)
    # Numerical tests at arbitrary loads and dwell times.
    rng=np.random.default_rng(20261215)
    err=[]
    for _ in range(500):
        a,b=np.sort(rng.uniform(.01,20,2));P=(a,rng.uniform(.3,90));Q=(b,rng.uniform(.3,90))
        err.append(abs(gap(P,Q)-(scalar([P,Q])-scalar([Q,P]))))
        assert gap(P,Q)<0
    report['max_algebra_error_nM_s_500']=max(err)
    assert max(err)<1e-10
    for i in [0,6,10,12,20]:
        p,t=kine(i);u,r=rates(i)
        report[str(i)]=dict(p_eq=p,tau_s=t,ku_per_s=u,kr_per_s=r)
    return report
def holds():
    ts=np.geomspace(.1,300,81)
    fs=np.linspace(0,20,101);rows=[];snapshots=[]
    for eta in [.6,0,-.6]:
        for f in fs:
            A=matrix(f,'matched',eta,prepared=True)
            z=initial();z=expm(A*ts[0])@z
            seq=[z[4]*G]
            for dt in np.diff(ts):
                z=expm(A*dt)@z;seq.append(z[4]*G)
            rows.extend((eta,f,t,v) for t,v in zip(ts,seq))
            if f in (0,10,20):assert abs(seq[-1]-G*(expm(A*ts[-1])@initial())[4])<1e-7
    out('S6_hold_maps',pd.DataFrame(rows,columns=['epsilon','force_pN','time_s','cAMP_nM']))
    f=np.linspace(0,20,101)
    for family,levels in [('prefactor',[.1,1,10]),('distance',[.7,1,1.3]),('matched',[.6,0,-.6]),('upper',[.4,1,1.6]),('lower',[.4,1,1.6])]:
        for factor in levels:
            rho,mult=(1,factor) if family=='prefactor' else (factor,1)
            v=rates(f,family,rho,mult)[0]
            y=[G*(expm(matrix(F,family,rho,mult,True)*30)@initial())[4] for F in f]
            snapshots.extend((family,factor,F,u,c) for F,u,c in zip(f,v,y))
    df=out('S6_bell_controls',pd.DataFrame(snapshots,columns=['family','factor','f_pN','ku_s1','cAMP_30s_nM']))
    return {k:g.cAMP_30s_nM.to_list() for k,g in df[df.f_pN==10].groupby('family')}


def waveforms():
    p=read('drg_digitized_2s.csv').query('trace==1 and time_s<=180')
    knots=p.time_s.to_numpy();q=p.normalized_tension.to_numpy()
    assert np.allclose(knots,np.arange(0,181,2))
    signal=2+10*(q-q.min())/np.ptp(q);f0=trapezoid(signal,knots)/180
    amp=min(12-f0,f0-2)
    data=[];metrics={'integral_pN_s':f0*180,'amplitude_pN':amp,'mean_pN':f0}
    old=read('history_metrics.csv').query("group=='A' and factor==1").set_index('protocol')
    assert abs(old.loc['single','complete_area_nM_s']-scalar([L,H]))<1e-7
    for kind in ['regular','drg']:
        fun=(lambda t: f0+amp*np.sin(2*np.pi*t/60)) if kind=='regular' else (lambda t: np.interp(t,knots,signal))
        states=[initial()];z=states[0];inputs=[]
        for l,r in zip(knots[:-1],knots[1:]):
            ts=np.linspace(l,r,11)
            inputs.extend(fun(ts[:-1]))
            sol=solve_ivp(lambda t,z:matrix(fun(t))@z,(l,r),z,t_eval=ts[1:],method='DOP853',rtol=3e-11,atol=3e-13)
            assert sol.success
            states.extend(sol.y.T);z=sol.y[:,-1]
        ac=area(z)
        aold=old.loc[kind,'complete_area_nM_s']
        assert abs(ac-aold)<1e-5 and abs(f0*180-old.loc[kind,'force_integral_pN_s'])<1e-7
        em=expm(matrix(0)*.2)
        for _ in range(500):
            z=em@z;states.append(z)
        inputs.extend(np.zeros(501))
        df=np.array(states);assert abs(area(z)-ac)<1e-6
        data.append(pd.DataFrame(dict(protocol=kind,time_s=np.arange(len(df))*.2,force_pN=inputs,d=df[:,0],cAMP_nM=G*df[:,4],reporter=df[:,5])))
        metrics[kind]=dict(area_nM_s=ac,absolute_difference_from_input_nM_s=abs(ac-aold))
    out('S7_histories',pd.concat(data,ignore_index=True));return metrics
def slab(N,D):
    length=10.;dx=length/N
    z=np.zeros(N+5);z[-1]=1.;dt=.1;outputs=[z[4:-1]]
    x=(np.arange(N)+.5)*dx
    for f,l in [L,H,(0.,80.)]:
        A=np.zeros((N+5,N+5));B=matrix(f)
        A[:4,:4]=B[:4,:4];A[:4,-1]=B[:4,6]
        A[4,3]=length/dx*G/TAUS[3]
        DD=np.diff(np.eye(N),axis=0)
        A[4:-1,4:-1]=-np.eye(N)/TAUS[3]-D/dx**2*DD.T@DD
        E=expm(A*dt)
        for j in range(round(l/dt)):
            z=E@z;outputs.append(z[4:-1])
    return x,np.array(outputs)
def spatial():
    report={};curves=[];snapshots=[];uniform=hist([L,H])[0].cAMP_nM.to_numpy()
    for D in (1,10):
        x,C=slab(80,D);xf,T=slab(160,D)
        err=abs(C.mean(1)-uniform).max()
        errx=abs(T.reshape(len(T),80,2).mean(2)-C).max()
        report[str(D)]=dict(max_mean_error_nM=err,max_grid_error_nM=errx,peak_proximal_nM=max(C[:,0]),peak_distal_nM=max(C[:,-1]))
        assert err<1e-8 and errx<.01
        curves.append(pd.DataFrame(dict(D_um2_s=D,time_s=np.arange(len(C))*.1,near_nM=C[:,0],far_nM=C[:,-1],mean_nM=C.mean(1))))
        for t in [60.,80.,84.,100.,120.]:
            snapshots.extend((D,t,u,y) for u,y in zip(x,C[round(t*10)]))
    out('S7_diffusion',pd.concat(curves,ignore_index=True))
    out('S7_diffusion_profiles',pd.DataFrame(snapshots,columns=['D_um2_s','time_s','x_um','c_nM']))
    return report
if __name__=='__main__':
    verified()
    report=dynamic()
    report['folded_hold_10pN_30s_nM']=holds()
    report['histories']=waveforms()
    report['spatial']=spatial()
    dump('signaling_summary',report)
    print('Swapped plateaux, 500 identities, hold maps, waveform and finite-volume controls passed.')

