"""Cross-check the article with alternative algorithms. No MD engine, no experimental fit."""
from common import O,I,RT,KT,CE,read,verified,out,dump,np,pd
from scipy.integrate import solve_ivp
from scipy.optimize import linprog
import json
def get(name):return pd.read_csv(O/(name+'.csv'))
def report(name):return json.loads((O/(name+'_summary.json')).read_text(encoding='utf8'))

def networks():
    # A second route to the compliance uses a directly accumulated Hessian and a
    # KKT rigid-body constraint rather than the eigenvector/low-rank analysis.
    CAs=get('F2_ca_coordinates').query('model==1')
    tail=get('F2_ectodomain_trace').query('505<=residue<=570')
    iso=get('F2_perturbation').query('model==1 and factor==2')
    ext=get('S1_extended_network').query('model==1')
    pairs=get('F2_backbone_screen').query('selected==1')
    co=['x_nm','y_nm','z_nm']
    from scipy.spatial import cKDTree
    def check(r,a,rc,cut=False):
        n=len(r);center=r-r.mean(0)
        D=np.diff(np.stack([r[:3].mean(0),r[a:a+3].mean(0)]),axis=0)[0]
        B=np.zeros_like(r);B[:3]=-D/(3*np.linalg.norm(D));B[a:a+3]=-B[0]
        H=np.zeros((n,3,n,3));edges=[]
        for i,j in sorted(cKDTree(r).query_pairs(rc)):
            if cut and i<3 and a<=j<a+3:continue
            w=r[i]-r[j];w=w/np.linalg.norm(w)
            K=np.outer(w,w);edges.append((i,j,w))
            H[i,:,i,:]+=K;H[j,:,j,:]+=K
            H[i,:,j,:]-=K;H[j,:,i,:]-=K
        H=H.reshape(3*n,3*n)
        U=np.array([(r*0+v).ravel() for v in np.eye(3)]+[np.cross(center,v).ravel() for v in np.eye(3)])
        C=[]
        for row in pairs.itertuples():
            i,j=row.i-400,row.j-400
            A=np.zeros_like(r);A[i]=(r[i]-r[j])/np.linalg.norm(r[i]-r[j]);A[j]=-A[i]
            C.append(A.ravel())
        C=np.array(C);M=np.column_stack([B.ravel(),C.T])
        def inverse(H):
            L=np.block([[H,U.T],[U,np.zeros((6,6))]])
            return np.linalg.solve(L,np.vstack([M,np.zeros((6,6))]))[:-6]
        sol=inverse(H);v=M.T@sol
        share=v[1:,0]@np.linalg.solve(v[1:,1:],v[1:,0])/v[0,0]
        if n==105:
            v1=M.T@inverse(H+C.T@C)
            return share,1-v1[0,0]/v[0,0],1-np.trace(v1[1:,1:])/np.trace(v[1:,1:])
        u=sol[:,0].reshape(-1,3)
        scores=[((u[i]-u[j])@w)**2/v[0,0] for i,j,w in edges if i<=104 and j>=110]
        return share,sum(scores)
    err=[]
    for r in iso.itertuples():
        got=check(CAs[co].values,102,r.rc_nm)
        err.extend(np.abs(np.array(got)-[r.limit,r.fractional_drop_compliance,r.fractional_drop_local_variance]))
    for r in ext[ext.anchor_start.isin([502,503,524,525,542,549,568])].itertuples():
        for cut in [False,True]:
            got=check(pd.concat([CAs,tail])[co].values,r.anchor_start-400,r.rc_nm,cut)
            expected=[r.fraction_shared_after_deletion,r.interface_after_deletion] if cut else [r.fraction_shared,r.cross_interface_energy]
            err.extend(np.abs(np.array(got)-expected))
    assert max(err)<1e-8
    full=get('S1_extended_network')
    assert len(full)==1005 and not full.duplicated(['model','rc_nm','anchor_start']).any()
    mx=full[['fraction_shared','fraction_shared_after_deletion']].max().max()
    assert mx<.015
    table=get('F2_anchor_interface')
    loc=table.groupby('rc_nm').cross_interface_energy.idxmax()
    assert table.loc[loc,'anchor_start'].tolist()==[524,524,525]
    loc=table.groupby('rc_nm').interface_after_deletion.idxmax()
    assert table.loc[loc,'anchor_start'].tolist()==[542,524,524]
    assert np.max(abs(table.cross_interface_energy-table.interface_gap10))<1e-10
    assert np.allclose(table.loc[table.groupby('rc_nm').interface_gap0.idxmax(),'anchor_start'],[524,524,525])
    return dict(isolated_KKT=3,extended_KKT=42,largest_abs_discrepancy=max(err),max_extended_fraction=mx)
def finite_means():
    raw=read('07_structure_p1ab.csv')
    yfull=get('S2_minimax')
    results={}
    for key in ['Q','fb','fa']:
        xi=np.r_[raw.xi_A,raw.xi_B];y=np.r_[raw[key+'_A'],raw[key+'_B']]
        order=np.argsort(xi);y=y[order];m=len(y)
        assert np.all(np.diff(xi[order])>0)
        # Minimize E with |s_i-g_i|<=E and g_{i+1}<=g_i.
        D=np.diff(np.eye(m),axis=0);I0=np.eye(m);c=np.eye(m+1)[-1]
        A=np.vstack([np.c_[I0,-np.ones(m)],np.c_[-I0,-np.ones(m)],np.c_[D,np.zeros(m-1)]])
        lp=linprog(c,A_ub=A,b_ub=np.r_[y,-y,np.zeros(m-1)],bounds=(0,1),method='highs')
        assert lp.success
        ref=yfull[yfull.metric==key].point_error.abs().max()
        assert abs(lp.fun-ref)<1.e-11
        results[key]=float(lp.fun)
    caps=get('S2_capacity').query('hypothetical_denominator==105 and region_size==22')
    pos=caps[caps.excess_after_rounding>0]
    assert np.allclose(pos.centre_nm,[1.8,1.9,4.8]) and np.allclose(pos.excess_after_rounding,[2.8745,.8585,9.0275])
    return results
def gradients():
    x,g=read('01_pmf_1d.csv').values.T
    s=get('F3_profile')
    ix=np.flatnonzero((x>=.5)&(x<=10.5))
    signed=(g[ix+4]+g[ix+3]-g[ix-3]-g[ix-4])/(14*RT*.053)
    error=np.max(abs(signed-s.smooth_signed_kBT_nm))
    assert error<1.e-9 and len(signed)==188
    pr=read('02_pmf_bootstrap_200.csv')
    draws=pr[[f'rep{i}' for i in range(200)]].to_numpy()
    assert draws.shape==(12,200) and np.unique(draws,axis=1).shape[1]==200
    v=np.cov(draws);diff=np.diff(np.eye(len(pr)),axis=0)
    sd=np.sqrt(np.diag(diff@v@diff.T))/(RT*np.diff(pr.xi_nm))
    assert np.min(np.diff(draws,axis=0))>0
    serr=max(abs(sd-get('F3_paired_secants').boot_abs_sd_kBT_nm))
    assert serr<1e-10
    m=read('08_fes_2d_xi_q.csv');b=read('09_q_profiles.csv')
    assert len(m)==2501 and (m.G_kJ_mol==m.G_kJ_mol.max()).sum()==1009
    m['aligned']=m.G_kJ_mol-m.groupby('xi_3D_nm').G_kJ_mol.transform('min')
    merged=b.merge(m,on=['q_native','xi_3D_nm'],validate='one_to_one')
    assert len(merged)==len(b)==451
    dev=max(abs(merged.aligned-merged.G_minus_min_kJ_mol))
    assert dev<.001001
    return dict(stencil_discrepancy_per_nm=error,secant_sd_discrepancy_per_nm=serr,metad_max_rounding_discrepancy_kJmol=dev)

def slope_optimum():
    from landscape import grid,at,envelope
    z=grid();x=z[0]
    delta=[]
    star=report('landscape')['midpoint']['force_pN']
    for force in [35.,36.,37.,38.,star,39.,40.,41.,42.]:
        d,p=at(z,force)
        # Allocate probability masses, not indicator values. The optimizer does not
        # use a quantile, threshold, covariance decomposition or the median rule.
        c=-(x-x@p)/KT
        q=d['conditional']
        lp=linprog(c,A_eq=np.ones((1,len(p))),b_eq=[q],bounds=list(zip(np.zeros(len(p)),p)),
                   method='highs',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
        assert lp.success
        b=envelope(z,force)
        delta.append(abs(-lp.fun-b['matched_mean_bound']))
        assert d['cond_slope_per_pN']>=-lp.fun-1e-9
    assert max(delta)<1.e-8
    return dict(forces_tested=len(delta),max_abs_difference_per_pN=max(delta))
def kinetics():
    s=report('signaling')
    # Integrate physical concentrations, total area and a separate reporter,
    # starting from the absolute equilibrium occupancy. Do not use the original
    # rate, area, matrix or tail routines.
    zero=.001/.501
    def solve(steps,model):
        init=[zero,0.,0.,0.,0.,0.,0.,0.]
        for F,w in [*steps,(0.,500.)]:
            if not w:continue
            u=.001*1000**(F/20);v=.5*np.exp(-F/5);p=u/(u+v)
            if model=='clock':u,v=.501*p,.501*(1-p)
            if model=='affine':
                tau=1/.501+8*(p-zero)
                u,v=p/tau,(1-p)/tau
            assert abs(u*(1-p)-v*p)<1e-13 and u>0 and v>0
            def fun(t,y):
                r,a,b,c,x,z,area,rep=y
                return [u*(1-r)-v*r,2*(r-zero-a),2*(a-b),b-c,c-x/10,(x/10-z)/2,x,10*z]
            sol=solve_ivp(fun,(0,w),init,method='DOP853',rtol=2e-12,atol=2e-14)
            assert sol.success
            init=sol.y[:,-1]
        assert max(abs(init[:6]-[zero,0,0,0,0,0]))<1e-10
        assert abs(init[-1]-init[-2])<1e-8
        return init[-2]
    errors=[];rows=[];inc=[]
    for name in ['both','affine','clock']:
        gaps=[]
        for w in [0,5,10]:
            a,b=(6.,60.),(12.,20.)
            first=solve([a,b,(10.,w)],name);second=solve([b,a,(10.,w)],name)
            gaps.append(first-second)
            rows.append(dict(model=name,probe_duration_s=w,LH_area_nM_s=first,HL_area_nM_s=second,difference=first-second))
            if w==0:
                errors.extend([abs(first-s[name]['LH_nM_s']),abs(second-s[name]['HL_nM_s'])])
        d5,d10=gaps[1]-gaps[0],gaps[2]-gaps[0]
        if name=='clock':assert max(abs(d5),abs(d10),abs(gaps[0]))<1e-8
        else:
            tau=-5/np.log(d10/d5-1)
            inc.append(abs(tau-s[name]['third_level_fit']['recovered_tau_s']))
            errors.extend([abs(d5-s[name]['third_level_fit']['increment_5s_nMs']),
                           abs(d10-s[name]['third_level_fit']['increment_10s_nMs'])])
    assert max(errors)<1e-8 and max(inc)<1.e-7
    out('validation_pulses',rows)
    return dict(direct_integration_protocols=18,max_area_discrepancy_nM_s=max(errors),max_time_discrepancy_s=max(inc))
def window_replay():
    # A scalar loop and the Gibbs ratio are independent of the batch projection code.
    from math import fsum,exp,log,atanh,sqrt
    profile=read('01_pmf_1d.csv')
    observed=read('04_window_table.csv')
    trace=get('S4_restrained_means')
    pairs=get('S4_moment_check')
    grid=[tuple(t) for t in profile.to_numpy() if .5<=t[0]<=10.5]
    err=[];moments=[];KL=[]
    for rec in trace.itertuples():
        lam=rec.centre_nm
        bias=[(.5*1000*(lam-x)**2+G)/RT for x,G in grid]
        low=min(bias)
        lin=np.array([exp(low-f) for f in bias])
        prob=lin/fsum(lin)
        mu=fsum(px*x for px,(x,_) in zip(prob,grid))
        var=fsum(px*(x-mu)**2 for px,(x,_) in zip(prob,grid))
        err.extend([abs(mu-rec.predicted_mean_nm),abs(sqrt(var)-rec.predicted_sd_nm)])
        logp=-np.asarray(bias)+low-log(fsum(lin))
        moments.append((lam,mu,var,prob,logp))
    gaps=[]
    for (a,x,v,p,u),(b,y,w,q,t) in zip(moments,moments[1:]):
        J=(q-p)@(t-u)
        implied=(b-a)*(y-x)*1000/RT
        KL.append(abs(J-implied))
        ratio=abs(y-x)/sqrt(2*(v+w)+(y-x)**2)
        gaps.append(J-4*ratio*atanh(ratio))
    assert min(gaps)>-1e-10 and max(KL)<1e-10 and max(err)<1e-9
    direct=[]
    for i in range(len(observed)-1):
        a=observed.iloc[i];b=observed.iloc[i+1]
        d=b.mean_xi_nm-a.mean_xi_nm
        j=(b.centre_nm-a.centre_nm)*d*1000/RT
        t=abs(d)/sqrt(d*d+2*(a.sd_nm**2+b.sd_nm**2))
        # Ratio of two Bernoulli probabilities gives the same divergence floor.
        lower=2*t*log((1+t)/(1-t))
        direct.append(lower-j)
    pairerr=max(abs(np.asarray(direct)-pairs.excess))
    assert pairerr<1e-9 and sum(np.array(direct)>0)==sum(pairs.rounding_robust)==9
    assert len(trace)==102 and len(pairs)==113
    # Independent equality case for a two-point distribution with equal variances.
    for theta in [.01,.4,.73,.98]:
        a=(1.+theta)/2;b=1.-a
        assert abs(2*(a-b)*log(a/b)-4*theta*atanh(theta))<1e-10
    return dict(projected_centres=len(trace),max_moment_error_nm=max(err),
                biased_distribution_pairs=len(gaps),max_divergence_identity_error=max(KL),
                minimum_slack_projected_distributions=min(gaps),observed_adjacent_pairs=len(pairs),
                observed_flags=int(sum(pairs.flag)),maximum_excess_discrepancy=pairerr)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    n=verified()
    results=dict(input_files=n,networks=networks(),monotone_fit_linear_program=finite_means(),
                 gradients=gradients(),window_checks=window_replay(),matched_slope_linear_program=slope_optimum(),pulse_integration=kinetics())
    dump('verification',results)
    print(json.dumps(results,indent=2))
