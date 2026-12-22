"""An explicit smooth equilibrium alternative to the two continuous Bell branches.

The finite support and state labels are fixed within each synthetic construction.
Neither the forces nor the rates are an atomistic calibration. The central
population comes independently from exponential tilting and from rate balance.
"""
from common import KT,np,pd,out,dump,verified
from design import factor,root_time,response
from kinetics import m,n,u0,r0,G
from scipy.special import softmax
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from numpy.testing import assert_allclose as close

x0=1.5
dx=KT*(m+n)
b=.6*m
join=10.
p0=u0/(u0+r0)
delta=KT*b
def states(sgn):
    """Intrinsic within-state extension laws and zero-force weights."""
    rows=[]
    for j in (0,1):
        x=x0+j*dx
        if (sgn==1 and j==0) or (sgn==-1 and j==1):
            vals=[(x+r*delta,np.exp(-r*b*join)/(2*np.cosh(b*join))) for r in (-1.,1.)]
        else:vals=[(x,1.)]
        for X,w in vals:rows.append([sgn,j,X,w,w*(p0 if j else 1-p0)])
    return pd.DataFrame(rows,columns=['sign','state','extension_nm','conditional_mass','base_mass'])
def rates(f,s):
    f=np.asarray(f)
    corr=np.log(np.cosh(b*join))-np.log(np.cosh(b*(f-join)))
    u=u0*np.exp(m*f+s*corr)
    v=r0*np.exp(-n*f)
    return u,v
def calc(f,t,s):
    u,v=rates(f,s)
    return G*(u/(u+v)-p0)*factor(1/(u+v),t)
def run():
    verified()
    fs=np.linspace(0.,20.,201)
    sections=[];curves=[];vals=[];cvs=[];errs=[]
    for sign in [1,0,-1]:
        d=states(sign)
        sections.append(d)
        close(d.groupby('state').conditional_mass.sum().values,1.,atol=1.e-13)
        assert .5<d.extension_nm.min()<=d.extension_nm.max()<10.5
        x=d.extension_nm.to_numpy()
        w=softmax(np.log(d.base_mass.to_numpy())[None,:]+fs[:,None]*x[None,:]/KT,axis=1)
        p=w[:,d.state.to_numpy()==1].sum(axis=1)
        u,v=rates(fs,sign)
        tau=1./(u+v)
        close(p,u/(u+v),rtol=1e-12,atol=1e-14)
        close(u[[0,-1]],[.001,1.],atol=1e-13)
        # The logarithmic derivatives are analytical and remain positive.
        slope=m-sign*b*np.tanh(b*(fs-join))
        assert slope.min()>0. and np.min(np.diff(p))>0.
        assert np.max(abs(w@(d.state.to_numpy()*x)-p*(w@x)-KT*p*(1-p)*(slope+n)))<1e-12
        for f,ui,vi,q,t,ds in zip(fs,u,v,p,tau,slope):
            plat=G*(q-p0)
            curves.append([sign,f,ui,vi,ds,q,t,plat,plat*factor(t,30.),root_time(t,plat,1.)])
        k=100;tt=tau[k];plat=G*(p[k]-p0)
        f30=brentq(lambda f:calc(f,30.,sign)-1.,0.,20.)
        fss=brentq(lambda f:calc(f,np.inf,sign)-1.,0.,20.)
        z=root_time(tt,plat,1.)
        assert np.isfinite(z)
        vals.append([sign,10,p[k],tt,plat,calc(10,30,sign),z,f30,fss])
        def rhs(t,z):
            dp,ar,ag,aa,c=z
            return [(p[k]-p0-dp)/tt,(dp-ar)/.5,(ar-ag)/.5,ag-aa,(G*aa-c)/10.]
        ts=np.unique(np.r_[0.,np.geomspace(.1,300.,101),30.,z])
        # Limit dense-output interpolation error over the long recovery of the fast stages.
        sol=solve_ivp(rhs,[0.,300.],np.zeros(5),t_eval=ts,method='DOP853',rtol=2e-11,atol=1e-12,max_step=.25)
        stiff=solve_ivp(rhs,[0.,300.],np.zeros(5),t_eval=ts,method='Radau',rtol=2e-11,atol=1e-12)
        assert stiff.success and np.max(abs(sol.y[4]-stiff.y[4]))<1.e-8
        assert sol.success and abs(sol.y[4,ts==z][0]-1.)<1.e-8
        for t,ref,independent in zip(ts,sol.y[4],stiff.y[4]):
            pred=plat*factor(tt,t)
            errs.extend((abs(pred-ref),abs(pred-independent)))
            sharp=response(10.,t,'eps',sign*.6)
            cvs.append([sign,t,pred,sharp])
        if sign==0:
            assert np.max([abs(x[2]-x[3]) for x in cvs if x[0]==0])<1.e-8
    assert max(errs)<1.e-8
    assert vals[0][5]>vals[1][5]>vals[2][5] and vals[-1][4]>1.
    out('S8_smooth_states',pd.concat(sections,ignore_index=True))
    out('S8_smooth_force',pd.DataFrame(curves,columns=['sign','force_pN','u_per_s','v_per_s','d_log_u_per_pN','p_equilibrium','tau_s','plateau_nM','c30_nM','time_1nM_s']))
    out('S8_smooth_time',pd.DataFrame(cvs,columns=['sign','hold_s','smooth_nM','piecewise_nM']))
    vv=out('S8_smooth_thresholds',pd.DataFrame(vals,columns=['sign','force_pN','p_equilibrium','tau_s','plateau_nM','c30_nM','time_1nM_s','f30_pN','fsteady_pN']))
    dump('smooth_summary',dict(extension_reference_nm=x0,translation_nm=dx,spread_nm=delta,b_per_pN=b,base_occupancy=p0,max_ode_error_nM=max(errs)))
    print(vv.to_string(index=False))
if __name__=='__main__':run()
