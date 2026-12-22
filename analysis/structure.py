"""Geometry, local harmonic response and finite-time structural contrasts."""
from common import I,O,read,out,dump,verified,np,pd
from scipy.spatial.distance import cdist
from scipy.linalg import eigh
from scipy.interpolate import PchipInterpolator
from scipy.stats import spearmanr
import itertools

def atoms(p):
    a={}; names={}
    for l in (I/p).read_text(encoding='ascii').splitlines():
        if l[:6]!='ATOM  ' or l[21]!='A' or l[16] not in (' ','A'): continue
        n=int(l[22:26])
        if 400<=n<=504:
            a[n,l[12:16].strip()]=np.array([float(l[k:k+8]) for k in (30,38,46)])/10.
            names[n]=l[17:20].strip()
    return a,names

def groups(x,first,last):
    return np.array([x[i,'CA'] for i in range(first,last+1)])
def unit(d):
    return d/np.linalg.norm(d)

def vector(r,X,Y):
    """Gradient of group-centre separation, with zero net force and torque."""
    X,Y=np.atleast_1d(X)-400,np.atleast_1d(Y)-400
    n=unit(r[Y].mean(0)-r[X].mean(0))
    b=np.zeros_like(r);b[X]-=n/len(X);b[Y]+=n/len(Y)
    assert np.linalg.norm(b.sum(0))<1e-12 and np.linalg.norm(np.cross(r,b).sum(0))<1e-12
    return b.ravel()

def structure():
    a,names=atoms('6V55.pdb')
    assert names[461]=='ILE' and set(range(400,505))-set(names)==set(range(473,477))
    end=np.mean(groups(a,502,504),axis=0)-np.mean(groups(a,400,402),axis=0)
    st=[]
    for i,j in itertools.product(range(401,413),range(495,505)):
        dno=np.linalg.norm(a[i,'N']-a[j,'O']);don=np.linalg.norm(a[i,'O']-a[j,'N'])
        st.append(dict(i=i,j=j,name_i=names[i],name_j=names[j],N_O_nm=dno,O_N_nm=don,
            min_NO_nm=min(dno,don),D_CA_nm=np.linalg.norm(a[i,'CA']-a[j,'CA']),selected=int(min(dno,don)<=.35)))
    df=out('F2_backbone_screen',st)
    pairs=[(v.i,v.j) for v in df.itertuples() if v.selected]
    assert len(pairs)==5 and sum(df.min_NO_nm<=.31)==5
    starts=[];tests=[];energies=[];all_dist=[];control=[];stiffen=[];screen_ctl=[]
    for m in (1,2,3,4,5):
        a1,b1=atoms(f'loop_model_{m:02d}_capped.pdb')
        assert len(b1)==105 and b1[461]=='THR' and [b1[z] for z in range(473,477)]==['ASP','VAL','ASN','LEU']
        r=groups(a1,400,504)
        assert np.allclose(r[-3:].mean(0)-r[:3].mean(0),end)
        starts.extend(dict(model=m,residue=i+400,resname=b1[i+400],x_nm=x,y_nm=y,z_nm=z,modelled_loop=int(473<=400+i<=476)) for i,(x,y,z) in enumerate(r))
        for i,j in pairs:
            assert np.allclose([r[i-400],r[j-400]],[a[i,'CA'],a[j,'CA']])
        C=np.array([vector(r,*p) for p in pairs])
        # Each linearly independent coordinate is normalized by its own variance.
        # The span calculation is independent of rotations and of spring scale.
        for rc in (1.,1.2,1.5):
            i,j=np.where(np.triu(cdist(r,r)<=rc,1))
            D=np.zeros((len(i),len(r),3))
            uv=r[j]-r[i];uv/=np.linalg.norm(uv,axis=1)[:,None]
            D[np.arange(len(i)),i]=-uv;D[np.arange(len(i)),j]=uv
            D=D.reshape(len(i),-1)
            for exclude in [False,True]:
                used=~((i<3)&(j>=102)) if exclude else np.ones(len(i),bool)
                H=D[used].T@D[used]
                ev,U=eigh(H)
                good=ev>1e-9*ev[-1]
                assert good.sum()==309 and ev.min()>-1e-9
                V=U[:,good]/np.sqrt(ev[good])
                W=C@V;Vd=W@W.T
                assert np.linalg.matrix_rank(Vd)==5
                for k in ([3] if exclude else [1,2,3,4,5]):
                    b=vector(r,list(range(400,400+k)),list(range(505-k,505)))
                    v=b@V
                    cov=W@v;var=v@v
                    frac=cov@np.linalg.solve(Vd,cov)/var
                    if k==3 and not exclude:
                        for radius in [.30,.31,.35,.39,.40,.45]:
                            rset=df.loc[df.min_NO_nm<=radius]
                            W0=np.array([vector(r,int(l),int(hj)) for l,hj in zip(rset.i,rset.j)])@V
                            c0=W0@v;V0=W0@W0.T
                            F0=c0@np.linalg.solve(V0,c0)/var
                            E0=np.linalg.inv(np.eye(len(c0))+V0)
                            screen_ctl.append(dict(model=m,rc_nm=rc,screen_nm=radius,n_links=len(c0),R2=F0,
                                doubling_global=c0@E0@c0/var,doubling_local=np.trace(V0@E0@V0)/np.trace(V0)))
                        # Enlarge the five link stiffnesses by factor 1+eta.
                        # Woodbury on the non-rigid subspace tests the exact finite perturbation.
                        pair_ids=[np.flatnonzero((i==l-400)&(j==h-400))[0] for l,h in pairs]
                        assert np.allclose(D[pair_ids],C)
                        for eta in (-.5,1.,9.):
                            Z=np.linalg.inv(np.eye(len(pairs))/eta+Vd)
                            global_drop=cov@Z@cov/var
                            local_drop=np.trace(Vd@Z@Vd)/np.trace(Vd)
                            assert eta<0 or 0<=global_drop<=frac
                            if m==1 and eta==1.:
                                # Direct inversion with perturbed springs.
                                e2,u2=eigh(H+eta*C.T@C)
                                h2=u2[:,6:]/np.sqrt(e2[6:])
                                assert abs(1-np.linalg.norm(b@h2)**2/var-global_drop)<1e-10
                                assert abs(1-np.linalg.norm(C@h2)**2/np.trace(Vd)-local_drop)<1e-10
                            stiffen.append(dict(model=m,rc_nm=rc,factor=1+eta,
                                fractional_drop_compliance=global_drop,fractional_drop_local_variance=local_drop,limit=frac))
                    # Mean fraction of total five-distance marginal variance accounted for.
                    tracefrac=cov@cov/var/np.trace(Vd)
                    assert -1e-10<=tracefrac<=frac+1e-9 and frac<=1+1e-9
                    rho=cov/np.sqrt(np.diag(Vd)*var)
                    u=V@v
                    assert np.linalg.norm(H@u-b)<1e-10
                    eps=D@u;score=eps**2*used/var
                    assert abs(score.sum()-1)<1e-10
                    sl=(i>=1)&(i<=12)&(j>=95)&(j<=104)
                    # The energy norm equals the derivative of compliance under a stiffness scaling.
                    selected_idx=[np.flatnonzero((i==ii-400)&(j==jj-400))[0] for ii,jj in pairs]
                    assert np.all(used[selected_idx])
                    assert abs(score[selected_idx].sum()-cov@cov/var)<1e-10
                    tests.append(dict(model=m,rc_nm=rc,anchor_size=k,drop_direct_3x3=int(exclude),
                        n_springs=used.sum(),zero_modes=(~good).sum(),reduced_compliance=var,
                        fraction_shared=frac,trace_fraction=tracefrac,max_individual_r2=max(rho**2),
                        energy_terminal_strands=score[sl].sum(),
                        screened_energy=(cov@cov)/var,
                        energy_cross_at_anchors=score[sl & (i<k)&(j>=105-k)].sum(),
                        anchor_fraction=score[(i<k)&(j>=105-k)].sum(),
                        max_residual=np.max(np.abs(H@u-b))))
                    for (l,h),c,t,rx in zip(pairs,cov,np.diag(Vd),rho):
                        all_dist.append(dict(model=m,rc_nm=rc,anchor_size=k,drop_direct_3x3=int(exclude),
                            i=l,j=h,signed_correlation=rx,r2=rx*rx,conditional_variance_fraction=1-rx*rx,
                            compliance_normalised_shift=c/var))
                    if m==1 and rc==1.2 and k==3 and not exclude:
                        for ii,jj,ww in zip(i,j,score):
                            energies.append(dict(i=ii+400,j=jj+400,energy_fraction=ww))
                        # Locate the overlap among all cross-strand distances, including a
                        # nearby positive control. These 120 distances are not independent.
                        CC=np.array([vector(r,row.i,row.j) for row in df.itertuples()])
                        WW=CC@V; zz=(WW@v)/np.sqrt((WW**2).sum(axis=1)*var)
                        for row,w in zip(df.itertuples(),zz):
                            control.append(dict(i=row.i,j=row.j,signed_correlation=w,r2=w*w,selected=row.selected))
                        # Compare all five-link subsets of the 17 close C-alpha pairs.
                        pool=np.flatnonzero(df.D_CA_nm.values<=.60)
                        select=set(np.flatnonzero(df.selected.values==1))
                        assert len(pool)==17 and select.issubset(pool)
                        B=WW[pool];w=B@v;D0=B@B.T
                        comb=np.array(list(itertools.combinations(range(len(pool)),5)))
                        mat=D0[comb[:,:,None],comb[:,None,:]];q=w[comb]
                        inv=np.linalg.solve(mat,q[:,:,None])[:,:,0]
                        fits=(inv*q).sum(1)/var
                        drop=(np.linalg.solve(mat+np.eye(5),q[:,:,None])[:,:,0]*q).sum(1)/var
                        match=np.array([set(pool[a])==select for a in comb])
                        assert match.sum()==1 and abs(fits[match][0]-frac)<1e-10
                        combos=pd.DataFrame(pool[comb],columns=['pair_row_'+str(h) for h in range(1,6)])
                        combos['r2']=fits;combos['doubling_fractional_drop']=drop;combos['screen']=match.astype(int)
                        out('S1_geometry_control',combos)
                        subset=dict(n=len(fits),min_R2=fits.min(),median_R2=np.median(fits),max_R2=fits.max(),
                                n_below=int((fits<fits[match][0]-1e-10).sum()))
                        # A second, independent finite-difference check on each distance derivative.
                        h=1e-4;up=u.reshape(-1,3)
                        for (l,hj),cv in zip(pairs,cov):
                            def length(t):
                                y=r+t*up
                                return np.linalg.norm(y[l-400]-y[hj-400])
                            assert abs((length(h)-length(-h))/(2*h)-cv)<1e-9
    out('F2_ca_coordinates',starts);out('F2_response_edges',energies)
    t=out('F2_elastic_sensitivity',tests);out('F2_rung_distances',all_dist);ct=out('F2_cross_strand_response',control)
    t0=t[(t.anchor_size==3)&(t.drop_direct_3x3==0)]
    t1=t0[(t0.model==1)&(t0.rc_nm==1.2)].iloc[0]
    info=dict(centroid_distance_nm=np.linalg.norm(end),pairs=pairs,
        n_pair_min_under_030=int(sum(df.min_NO_nm<=.30)),n_pair_min_under_031=int(sum(df.min_NO_nm<=.31)),
        n_pair_min_under_040=int(sum(df.min_NO_nm<=.40)),
        min_NO_nm=df[df.selected==1].min_NO_nm.to_list(),
        all_cross_strand_fraction=[t0.energy_terminal_strands.min(),t0.energy_terminal_strands.max()],
        five_screened_fraction=[t0.screened_energy.min(),t0.screened_energy.max()],
        reference_all_cross_strand=t1.energy_terminal_strands,
        reference_direct_cross=t1.energy_cross_at_anchors,
        reference_screened=t1.screened_energy,
        ref=t1.to_dict(),standard_range_R2=[t0.fraction_shared.min(),t0.fraction_shared.max()],
        standard_range_trace_loss=[t0.trace_fraction.min(),t0.trace_fraction.max()],
        varied_anchor_range_R2=[t[t.drop_direct_3x3==0].fraction_shared.min(),t[t.drop_direct_3x3==0].fraction_shared.max()],
        no_direct_range_R2=[t[t.drop_direct_3x3==1].fraction_shared.min(),t[t.drop_direct_3x3==1].fraction_shared.max()],
        max_control=ct.loc[ct.r2.idxmax()].to_dict())
    out('S1_screen_controls',screen_ctl)
    st=out('F2_perturbation',stiffen);s1=st[st.factor==2]
    info['five_of_seventeen']=subset
    info['stiffness_doubling']={'global_range':[s1.fractional_drop_compliance.min(),s1.fractional_drop_compliance.max()],
         'local_range':[s1.fractional_drop_local_variance.min(),s1.fractional_drop_local_variance.max()],
         'reference':s1[(s1.model==1)&(s1.rc_nm==1.2)].iloc[0].to_dict()}
    ref=ct[(ct.i>=403)&(ct.j<502)]
    info['max_control_outside_anchors']=ref.loc[ref.r2.idxmax()].to_dict()
    info['control_count']=dict(all=len(ct),outside=len(ref),r2_under_1pct=int((ref.r2<.01).sum()))
    print('Geometry and network controls verified.')
    return info

def paired():
    d=read('07_structure_p1ab.csv').sort_values('centre_nm').reset_index(drop=True)
    assert len(d)==12 and d.centre_nm.is_unique
    x,y=d.xi_A.to_numpy(),d.xi_B.to_numpy()
    assert np.all(np.diff(x)>0) and np.all(np.diff(y)>0)
    d['offset_nm']=y-x
    groups={'short':np.arange(7),'long':np.arange(7,12)}
    result={'mean_offsets_nm':[np.min(y-x),np.median(y-x),np.max(y-x)]}; offsets=[]; interp=[]; inversions=[]; robust=[]; bounds=[]
    for name in ('Q','fb','fa'):
        a,b=d[name+'_A'].values,d[name+'_B'].values
        d['contrast_'+name]=a-b
        e=np.r_[x,y];t=np.r_[a,b];idx=e.argsort()
        dif=t[idx][None,:]-t[idx][:,None]
        i,j=np.unravel_index(np.triu(dif,1).argmax(),dif.shape)
        err=np.max(np.triu(dif,1))/2
        # Sharp discrete sup norm distance to the non-increasing cone.
        pred=np.maximum.accumulate(t[idx][::-1])[::-1]-err
        assert np.all(np.diff(pred)<=1e-12) and abs(np.max(abs(pred-t[idx]))-err)<1e-10
        for ii,ix in enumerate(idx):inversions.append(dict(metric=name,mean_xi_nm=e[ix],centre_nm=d.centre_nm.values[ix%12],
            source='A' if ix<12 else 'B',observed=t[ix],minimax_fit=pred[ii],point_error=pred[ii]-t[ix],witness=int(ii in (i,j))))
        S,L=groups.values();cross=a[L,None]-b[S][None,:]
        for l,s in itertools.product(L,S):
            offsets.append(dict(metric=name,centre_A_nm=d.centre_nm[l],centre_B_nm=d.centre_nm[s],
                xi_A_nm=x[l],xi_B_nm=y[s],long_A_minus_short_B=a[l]-b[s]))
        result[name]=dict(min_gap=np.min(a-b),median_gap=np.median(a-b),max_gap=np.max(a-b),
            ranges_by_preparation=[[a.min(),a.max()],[b.min(),b.max()]],min_cross=cross.min(),max_cross=cross.max(),n_cross_positive=int(sum((cross>0).flat)),
            unavoidable_max_error=err,witness_x=[e[idx[i]],e[idx[j]]],witness_value=[t[idx[i]],t[idx[j]]],
            centre_rms_lower_bound=np.sqrt(np.mean((a-b)**2))/2)
        # A preparation-independent monotone conditional mean requires enough
        # extension variance to permit reversals of the order of independent draws.
        delta=x[L,None]-y[S][None,:]
        req=delta*np.sqrt(cross.clip(min=0)/(1-cross))
        result[name]['cantelli_required_rss_sd_nm']=[req.min(),req.max()]
        # Exact minimax checks on nominal instead of measured means, ties included.
        tab=[]
        for z in [None]+list(range(12)):
            kept=np.ones(12,bool)
            if z is not None: kept[z]=False
            jj=np.tile(kept,2)
            for what,pos in [('centre',np.tile(d.centre_nm,2)),('mean',e)]:
                v=t[jj];u=pos[jj]
                E=np.maximum(np.where(u[:,None]<=u[None,:],v[None,:]-v[:,None],0),0).max()/2
                g=np.max(np.where(u[:,None]<=u[None,:],v[None,:],-np.inf),axis=1)-E
                assert abs(abs(g-v).max()-E)<1e-9
                tab.append(dict(metric=name,abscissa=what,omit_nm='none' if z is None else d.centre_nm[z],error=E))
        bounds.extend(tab)
        result[name]['omit_range_E']=[min(u['error'] for u in tab[2:] if u['abscissa']=='mean'),
                                     max(u['error'] for u in tab[2:] if u['abscissa']=='mean')]
        for band,ids in groups.items():
            left=max(x[ids][0],y[ids][0]);right=min(x[ids][-1],y[ids][-1])
            grid=np.unique(np.r_[x[ids],y[ids],left,right])
            g=grid[(grid>=left)&(grid<=right)]
            aa=np.interp(g,x[ids],a[ids]);bb=np.interp(g,y[ids],b[ids])
            for xx,uu,vv in zip(g,aa,bb):interp.append(dict(metric=name,region=band,xi_nm=xx,A=uu,B=vv,contrast=uu-vv))
            result[name][band]=dict(median_gap=np.median(a[ids]-b[ids]),overlap=[left,right],linear_range=[np.min(aa-bb),np.max(aa-bb)])
            for omit in [None]+list(ids):
                q=ids[ids!=omit] if omit is not None else ids
                mid=np.linspace(max(x[q][0],y[q][0]),min(x[q][-1],y[q][-1]),1001)
                for method in ['linear','PCHIP']:
                    fun=lambda z,s: np.interp(mid,z[q],s[q]) if method=='linear' else PchipInterpolator(z[q],s[q])(mid)
                    ctr=fun(x,a)-fun(y,b)
                    robust.append(dict(metric=name,band=band,omit_nm='none' if omit is None else d.centre_nm[omit],method=method,
                                      left_nm=mid[0],right_nm=mid[-1],min_gap=ctr.min(),max_gap=ctr.max()))
    assert (d.contrast_fb.abs()>d.contrast_fa.abs()).all()
    assert (d.contrast_Q>0).all() and (d.contrast_fb>0).all()
    result['rho_dQ_dBeta']=spearmanr(d.contrast_Q,d.contrast_fb).statistic
    result['cross_min_separation_nm']=np.min(x[7:])-np.max(y[:7])
    # A conditional capacity bound. The original secondary-structure mask is
    # unavailable. Do not equate these beta-equivalent differences to observed sites.
    scaffold=[]
    for N in (75,101,105,107):
        for n_terminal in (22,26,30):
            for row in d.itertuples():
                delta=row.fb_A-row.fb_B
                residual=max(0.,(delta-.0001)*N-n_terminal)
                scaffold.append(dict(centre_nm=row.centre_nm,hypothetical_denominator=N,region_size=n_terminal,
                    delta_beta=delta,mean_difference=N*delta,excess_after_rounding=residual,
                    lower_share=residual/max((delta-.0001)*N,1e-16)))
    out('S2_capacity',scaffold)
    export_table(d)
    out('F2_pair_means',d);out('F2_interpolation',interp);out('S2_minimax',inversions)
    rs=out('S2_sensitivity',robust)
    result['robust_min']=rs.groupby('metric').min_gap.min().to_dict()
    out('S2_deletion_bounds',bounds)
    tmp=pd.DataFrame(offsets)
    D=tmp.long_A_minus_short_B.clip(lower=0)
    gap=tmp.xi_A_nm-tmp.xi_B_nm
    tmp['required_rss_sd_nm']=gap*np.sqrt(D/(1-D))
    out('F2_cross_band',tmp)
    print('Paired summaries, ordering bounds and common-support controls verified.')
    return result

def export_table(d):
    """Typeset the original trajectory means using their archived precision."""
    from common import R
    rows=[]
    fields=['Q_A','Q_B','fb_A','fb_B','fa_A','fa_B']
    for i,r in d.iterrows():
        if i==7:rows.append(r'\addlinespace[2.5pt]')
        items=[f'{r.centre_nm:.2f}',f'{r.xi_A:.3f}',f'{r.xi_B:.3f}']+[f'{r[k]:.4f}' for k in fields]
        rows.append(' & '.join(items)+r' \\')
    rows.append(r'\bottomrule')
    (R/'sections').mkdir(parents=True,exist_ok=True)
    (R/'sections'/'table_means.tex').write_text('\n'.join(rows)+'\n',encoding='ascii')

if __name__=='__main__':
    verified();dump('structural_summary',dict(geometry=structure(),contrasts=paired()))
