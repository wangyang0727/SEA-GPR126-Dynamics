"""Matched ratio, matched speed and continuous two-slope controls.
All outputs are excess cAMP from each model's own equilibrium at f=0.
The optional high and low branch controls are equilibrium-start controls too.
"""
from common import np,pd,out,dump,verified,KT,O
from kinetics import kine,TAUS,G,m,n,u0,r0
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.special import expit
from scipy.integrate import solve_ivp
from numpy.testing import assert_allclose as close
F=np.linspace(0.,20.,101)
T=np.unique(np.r_[np.geomspace(.1,300,91),30.])
families={'ratio':(.9,1.,1.1),'speed':(.5,1.,2.),'eps':(.6,0.,-.6),
          'upper':(.4,1.,1.6),'lower':(.4,1.,1.6)}
def pair(f,key,level):
    if key in ['speed','ratio']:
        p,t=kine(f)
        if key=='speed':t=t/level
        else:p=expit((m+n)*level*f-np.log(r0/u0))
        return p,t
    return kine(f,'matched' if key=='eps' else key,level)
def system(tau):
    M=np.zeros((6,6))
    for i,t in enumerate((tau,*TAUS[:4])):
        M[i,i]=-1/t
        M[i,i-1]=1/t
    return M
def factor(tau,t):
    if np.isinf(t):return 1.
    return expm(system(tau)*t)[4,5]
def response(f,t,key,level):
    p,tau=pair(f,key,level)
    return G*(p-pair(0,key,level)[0])*factor(tau,t)
def root_time(tau,plat,c):
    if plat<=c:return np.nan
    return brentq(lambda z:plat*factor(tau,z)-c,0.,max(1000.,tau*100))
def run():
    verified()
    allrows=[];maps=[];seq=[];slopes=[];errs=[]
    for key,levels in families.items():
        for level in levels:
            p0,t0=pair(0,key,level)
            for f in F:
                p,t=pair(f,key,level);plat=G*(p-p0)
                xis=np.nan
                C=plat*factor(t,30.)
                t1=root_time(t,plat,1.)
                row=dict(family=key,level=level,f_pN=f,ku_per_s=p/t,kr_per_s=(1-p)/t,p_eq=p,p0=p0,
                        tau_s=t,c_inf_nM=plat,c30_nM=C,hold_1nM_s=t1,reached_1nM_at_equilibrium=int(plat>1))
                if key in ['ratio','speed','eps']:
                    for target,lab in [(.5,'05'),(2.,'20')]:
                        row['hold_'+lab+'nM_s']=root_time(t,plat,target)
                    if key=='eps' or (key=='speed' and level==1.):
                        zz=expm(T[:,None,None]*system(t))
                        cc=plat*zz[:,4,5]
                        assert cc.min()>=-1.e-10 and np.diff(cc).min()>=-2.e-10 and cc.max()<10.001
                        assert abs(cc[T==30.][0]-C)<1.e-10
                        maps.extend((key,level,f,a,b) for a,b in zip(T,cc))
                allrows.append(row)
            if key in ['speed','ratio','eps']:
                p,t=pair(10.,key,level);plateau=G*(p-p0)
                temp=np.unique(np.r_[0.,np.geomspace(.1,180,151),10,30.,60.,120.])
                cf=expm(temp[:,None,None]*system(t))[:,4,5]
                seq.extend((key,level,10.,a,b,c) for a,b,c in zip(temp,plateau*cf,cf))
                for target in [.5,1.,2.]:
                    for when in [np.inf,30.]:
                        z=brentq(lambda f:response(f,when,key,level)-target,0.,20.)
                        if np.isinf(when):zinf=z
                        else:z30=z
                    slopes.append(dict(family=key,setting=level,target_nM=target,force_inf_pN=zinf,
                           force_30s_pN=z30,time_at10_s=root_time(t,plateau,target),c_10pN_30s_nM=plateau*factor(t,30.),
                           c_10pN_inf_nM=plateau,half_plateau_s=root_time(t,plateau,plateau/2),tau_10_s=t))
            # Independent ODE propagation at three forces, including the join.
            for f in [6.,10.,15.]:
                p,t=pair(f,key,level)
                def rhs(s,z):
                    d,R,Gs,A,C=z
                    return [(p-p0-d)/t,(d-R)/.5,(R-Gs)/.5,Gs-A,(G*A-C)/10.]
                ans=solve_ivp(rhs,(0.,30.),np.zeros(5),method='DOP853',atol=1e-12,rtol=2.e-11)
                assert ans.success
                errs.append(abs(ans.y[-1,-1]-response(f,30.,key,level)))
    d=out('F5_F6_curves',allrows)
    out('F1_F6_windows',pd.DataFrame(maps,columns=['family','level','f_pN','hold_s','delta_c_nM']))
    out('F5_kinetic_slices',pd.DataFrame(seq,columns=['family','level','f_pN','hold_s','delta_c_nM','normalized']))
    s=out('F1_F5_F6_thresholds',slopes)
    # An independently written implementation in joint_tests.py uses an explicit Bell exponent.
    alt=pd.read_csv(O/'joint_12_design_windows.csv')
    assert np.all(s.family==alt.family)
    close(s[alt.columns[1:]],alt.iloc[:,1:],rtol=3e-9,atol=1e-9,equal_nan=True)
    assert max(errs)<1.e-8
    for key,variable in [('ratio','tau_s'),('speed','p_eq')]:
        pts=d[d.family==key].pivot(index='f_pN',columns='level',values=variable).values
        close(pts.max(1),pts.min(1),atol=1.e-13)
    eq=d[d.family=='eps']
    for k in [0,20]:
        assert np.ptp(eq.loc[eq.f_pN==k,'ku_per_s'].values)<1e-10
    for k in ('eps','ratio','speed'):
        for lv in families[k]:
            y=d[(d.family==k)&(d.level==lv)]
            assert np.min(np.diff(y.c30_nM.values))>0
    # At fixed rates after the join, different baseline subtractions remain visible.
    a=d[(d.family=='lower')&(d.f_pN==10)]
    assert np.ptp(a.ku_per_s.to_numpy())<1.e-12 and np.ptp(a.p0.to_numpy())>0.01
    curves=[]
    for key in ('ratio','speed','eps'):
        for level in families[key]:
            for hold in np.geomspace(3.6,300,121):
                xeq=brentq(lambda z: response(z,np.inf,key,level)-1.,0.,20.)
                if response(20.,hold,key,level)<1.:continue
                val=brentq(lambda z:response(z,hold,key,level)-1.,0.,20.)
                assert val+1e-8>=xeq and abs(response(val,hold,key,level)-1.)<1.e-8
                curves.append([key,level,hold,val,xeq])
    out('F5_F6_time_contours',pd.DataFrame(curves,columns=['family','level','hold_s','force_pN','asymptote_pN']))
    dump('design_summary',dict(ode_tests=len(errs),max_cAMP_error_nM=max(errs),levels=list(families.keys()),
                     comparison_rows=len(s),join_pN=10,force_limits_pN=[0,20]))
    print('Design windows passed. Maximum direct ODE error',max(errs))
if __name__=='__main__':run()
