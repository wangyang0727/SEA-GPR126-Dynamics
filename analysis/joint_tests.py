"""Fixed-label compatibility, response windows and probe identifiability.
This module reconstructs the joint-hypothesis tests directly from three archived
tables. The kinetic scenarios do not estimate native SEA rates. Run via run_all.py.
"""
from common import O,I,verified
verified()
import numpy as np
import pandas as pd
import scipy
from scipy.special import expit, softmax
from scipy.optimize import linprog,brentq
from scipy.linalg import expm
import hashlib,json,platform
files=['01_pmf_1d.csv','04_window_table.csv','07_structure_p1ab.csv']
info={'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,
      'scipy':scipy.__version__,'sha256':{f:hashlib.sha256((I/f).read_bytes()).hexdigest() for f in files}}
def save(key,p):
    pd.DataFrame(p).to_csv(O/('joint_'+key+'.csv'),index=False,float_format='%.12g')
RT=.008314462618*310
K=RT/.602214076
m=np.log(1000)/20
n=.2
F50=np.log(500)/(m+n)
def bell(f): return expit((m+n)*np.asarray(f)-np.log(500))
def tau(f): return 1/(.001*np.exp(m*np.asarray(f))+.5*np.exp(-n*np.asarray(f)))
if (I/'manifest.csv').exists():
    source_checks=pd.read_csv(I/'manifest.csv').set_index('filename')['sha256']
    for f in files:
        assert info['sha256'][f]==source_checks[f], f
x0,g0=np.loadtxt(I/files[0],delimiter=',',skiprows=1).T
assert len(x0)==200 and np.all(np.diff(x0)>0)
def grid(sub=1,lo=.5,hi=10.5,bow=0,linear=0):
    a=np.unique(np.r_[lo,x0[(x0>lo)&(x0<hi)],2.,8.5,hi])
    x=np.r_[np.linspace(a[:-1],a[1:],sub,endpoint=False).T.ravel(),hi]
    g=np.interp(x,x0,g0)+bow*np.sin(np.pi*(x-.5)/10)+linear*(x-.5)
    w=(np.diff(x,prepend=x[0])+np.diff(x,append=x[-1]))/2
    return x,np.log(w)-g/RT
def wt(A,f):
    x,b=A
    return softmax(b+np.asarray(f)[...,None]*x/K,axis=-1)
def top(r,q):
    cut=np.minimum(np.maximum(q-np.r_[0.,np.cumsum(r[::-1])[:-1]],0.),r[::-1])
    return np.divide(cut,r[::-1],out=np.zeros_like(cut),where=r[::-1]>0)[::-1]
def compare(A,f,q=None):
    x=A[0]; r=wt(A,f);avg=r@x
    q=bell(f) if q is None else q
    h=top(r,q)
    assert abs(h@r-q)<2e-12
    b=(r*h)@(x-avg)/K
    ub=r@abs(x-avg)/(2*K)
    d=(m+n)*q*(1-q)
    assert b<=ub+1.e-13
    return dict(force_pN=f,p_Bell=q,slope_Bell_pNinv=d,mean_nm=avg,
                fixed_mean_bound_pNinv=b,unrestricted_bound_pNinv=ub,slope_over_matched=d/b)
A=grid()
z=compare(A,F50)
info['half']={**z,'kBT_pN_nm':K,'Bell_effective_distance_nm':(m+n)*K,
       'max_effective_distance_at_half_nm':4*K*z['fixed_mean_bound_pNinv']}
assert abs(compare(A,38.5306301,.5)['fixed_mean_bound_pNinv']-.2424051)<2.e-7
ff=np.unique(np.r_[np.linspace(0,20,401),F50])
h_ref=top(wt(A,F50),.5)
ref=lambda f:wt(A,f)@h_ref
out=[]
for f in ff:
    r=wt(A,f); x=A[0]
    out.append({**compare(A,f),'compatible_control_p':r@h_ref,
                'compatible_control_slope_pNinv':(r*h_ref)@(x-r@x)/K})
save('01_local',out)
def tv(A,l,h):
    diff=abs(bell(h)-bell(l));d=.5*sum(abs(wt(A,h)-wt(A,l)))
    return dict(from_pN=l,to_pN=h,Bell_change=diff,TV=d,
         minimum_max_abs_error_lower_bound=max(0.,(diff-d)/2))
save('02_finite',[tv(A,l,h) for l,h in [(0,20),(6,12),(10,12),(11,12),(0,12),(6,16)]])
cases=[('original',{}),('refine x16',dict(sub=16)),('refine x64',dict(sub=64)),
       ('lower 0.4',dict(lo=.4)),('lower 0.6',dict(lo=.6)),('upper 9.0',dict(hi=9.)),
       ('sin +5 kJ/mol',dict(bow=5.)),('sin -5 kJ/mol',dict(bow=-5.)),
       ('tilt +1 kJ/mol/nm',dict(linear=1.)),('tilt -1 kJ/mol/nm',dict(linear=-1.))]
rows=[]
for key,kw in cases:
    G=grid(**kw)
    rows.append(dict(perturbation=key,**compare(G,F50),TV_0_20=tv(G,0,20)['TV'],TV_6_12=tv(G,6,12)['TV']))
save('03_profile_sensitivity',rows)
# Minimise max_j |sum_i rho_ji h_i - target_j|. One common fractional label in [0,1].
# These are deterministic finite-grid diagnostics, not p-values or confidence bounds.
def minimax(A,fs,targets):
    r=wt(A,fs); z=np.r_[np.zeros(r.shape[1]),1.]
    mtx=np.vstack([r,-r])
    sol=linprog(z,A_ub=np.c_[mtx,-np.ones(2*len(r))],b_ub=np.r_[targets,-targets],
                bounds=(0.,1.),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert sol.success,sol.message
    fit=r@sol.x[:-1];err=abs(fit-targets).max()
    assert abs(err-sol.fun)<1e-7
    return err,fit,sol.x[:-1]
mm=[]
for sub,step in [(1,1.),(1,.25),(1,.05),(4,.25)]:
    G=grid(sub);fs=np.arange(0,20+step/2,step)
    err,fit,hl=minimax(G,fs,bell(fs))
    mm.append(dict(subdivision=sub,delta_force=step,min_max_error=err,
        dense_check_error=abs(wt(G,ff)@hl-bell(ff)).max()))
    if step==.05:
        save('04_grid_projection',dict(force_pN=fs,Bell=bell(fs),minimax=fit,reference=ref(fs)))
        save('04_grid_labels',dict(xi_nm=G[0],one_minimax_solution=hl,reference=h_ref))
        mass=wt(G,fs)
        tvmat=np.asarray([.5*np.sum(np.abs(mass-row),axis=1) for row in mass])
        vs=(bell(fs)[None,:]-bell(fs)[:,None]-tvmat)/2
        i,j=np.unravel_index(vs.argmax(),vs.shape)
        info['strongest_two_point_on_grid']=tv(G,fs[i],fs[j])
        assert err>=vs.max()-1e-7
        info['feasible_control_max_error']=minimax(G,fs,ref(fs))[0]
save('04_minimax_convergence',mm)
info['minimax']=mm
info['control']={str(f):ref(f) for f in [0,6,10,12,20]}

# Point estimates across preparations. A trajectory mean is the unit of analysis here.
D=pd.read_csv(I/files[2]); assert len(D)==12
def monotone_error(x,y):
    # best sup norm residual to a nonincreasing curve, including tied coordinates
    return max(0.,np.max((y[None,:]-y[:,None])[x[:,None]<=x[None,:]]))/2
def structural(d,name):
    a=d[name+'_A'].to_numpy();b=d[name+'_B'].to_numpy()
    x=d.xi_A.to_numpy();y=d.xi_B.to_numpy()
    long=d.centre_nm.values>=4.8;short=d.centre_nm.values<=2.
    return dict(measure=name,n=len(d),min_pair=(a-b).min(),max_pair=(a-b).max(),median_pair=np.median(a-b),
      min_cross_gap=a[long].min()-b[short].max(),
      min_cross_separation=x[long].min()-y[short].max(),
      pooled=monotone_error(np.r_[x,y],np.r_[a,b]),A=monotone_error(x,a),B=monotone_error(y,b))
rows=[dict(omitted_centre_nm=drop,**structural(D[D.centre_nm!=drop],key))
      for drop in [-1.]+list(D.centre_nm) for key in ['Q','fb','fa']]
save('05_preparation',rows)
info['paired']={'min_xdiff_nm':min(D.xi_B-D.xi_A),'max_xdiff_nm':max(D.xi_B-D.xi_A),
                'all':rows[:3]}
W=pd.read_csv(I/files[1])
c,mu,sd=W[['centre_nm','mean_xi_nm','sd_nm']].values.T
assert len(W)==114 and np.all(np.diff(c)>0)
d=np.diff(mu)
def moment(scale=1.0):
    r=np.abs(d)/np.sqrt(2*scale**2*(sd[1:]**2+sd[:-1]**2)+d**2)
    return 4*r*np.arctanh(r)
implied=1000*np.diff(c)*d/RT
def window_est(sub=0):
    if sub==0:
        mask=(x0>=.5)&(x0<=10.5);x=x0[mask];b=-g0[mask]/RT
    else:x,b=grid(sub)
    r=softmax(b-500*(x-c[:,None])**2/RT,axis=1)
    return r@x
mask=(c>=.8)&(c<=10.2)
pr=window_est()
res=1000*(pr-mu)
save('06_windows',dict(centre_nm=c[mask],table_nm=mu[mask],predicted_nm=pr[mask],residual_pm=res[mask],
                       dense_residual_pm=1000*(window_est(16)-mu)[mask]))
save('06_pairs',dict(left_nm=c[:-1],right_nm=c[1:],implied=implied,minimum=moment(),
 failed_point_condition=implied<moment(),contains_added=(W.group.values[:-1]=='densified')|(W.group.values[1:]=='densified')))
info['windows']=dict(n_residuals=mask.sum(),median_abs_pm=np.median(abs(res[mask])),at2_nm=pr[c==2][0],
                     residual_at2_pm=res[c==2][0],dense_residual_at2_pm=1000*(window_est(16)-mu)[c==2][0],
                     failing_counts={str(a):sum(implied<moment(a)) for a in [1.,1.1,1.2]},
                     problematic_pairs=[[c[i],c[i+1]] for i in np.where(implied<moment())[0]])
# Test order and probe equations in Supplementary Note 6 through direct propagation of five linear ODEs and an area variable.
p0=bell(0);t0=tau(0)
def trace(seq,peq=bell,clock=tau):
    z=np.r_[np.zeros(6),1.]
    for f,t in seq:
        M=np.zeros((7,7));M[0,[0,-1]]=[-1/clock(f),(peq(f)-peq(0))/clock(f)]
        for j,tc in enumerate([.5,.5,1.,10.],1):
            M[j,j-1]=1/tc;M[j,j]=-1/tc
        M[5,4]=10.
        z=expm(M*t)@z
    missing=10*(clock(0)*z[0]+np.array([.5,.5,1.,10.])@z[1:5])
    return z[5],missing,z[5]+missing
s=[(6,60),(12,20)]
def js(t,clk=tau,peq=bell):
    add=[(10,t)] if t else []
    return np.array([trace(v+add,peq,clk) for v in (s,s[::-1])])
def probe(t,clk=tau,peq=bell):return (js(t,clk,peq)-js(0,clk,peq))[:,2]@[1.,-1.]
def det(clk,peq):
    a,b=s
    return 10*np.prod([-np.expm1(-t/clk(f)) for f,t in s])*(
           (peq(a[0])-peq(0))*(clk(b[0])-clk(0))-(peq(b[0])-peq(0))*(clk(a[0])-clk(0)))
models=[('Bell',tau,bell),('affine',lambda f:t0+8*(bell(f)-p0),bell),('constant',lambda f:t0,bell),
        ('fixed_label_example',tau,ref)]
tests=[]
for name,clk,peq in models:
    base=js(0,clk,peq)
    assert abs(det(clk,peq)-(base[0,-1]-base[1,-1]))<1e-9
    for t in [0.,5.,10.,15.,20.,25.,30.,40.]:
        z=js(t,clk,peq)
        jr=probe(t,clk,peq)
        jf=10*np.prod([-np.expm1(-d/clk(f)) for f,d in s])*(peq(12)-peq(6))*(clk(10)-clk(0))*(-np.expm1(-t/clk(10)))
        assert abs(jr-jf)<1e-8
        tests.append(dict(model=name,duration_s=t,area_at_end_LH=z[0,0],tail_LH=z[0,1],total_LH=z[0,2],
                  area_at_end_HL=z[1,0],tail_HL=z[1,1],total_HL=z[1,2],J_nM_s=jr,J_formula_nM_s=jf,
                  order_contrast_nM_s=z[0,2]-z[1,2]))
save('07_full_area',tests)
tt=tau(10)
Js=probe(5)/(-np.expm1(-5/tt))
info['full_area']=dict(data=js(0).tolist(),J5=probe(5),J10=probe(10),J15=probe(15),J30=probe(30),
   true_tau=tt,estimate_tau=-5/np.log(probe(10)/probe(5)-1),amplitude=Js,affine_tau=models[1][1](10))
# Any positive mixture of exponentials can give 1 < J(2t)/J(t) < 2.
# Normalize all amplitudes by J(infinity). Only like-signed nonzero modes permit the variance proof.
mix=[]
for name,amps,times in [('single',[1.],[tt]),('two_equal',[.5,.5],[3.,30.])]:
    for t in [2.5,5.,10.,15.,20.]:
        a=np.array(amps);r=np.exp(-t/np.array(times));w=a*(1-r);w=w/w.sum()
        j1,j2,j3=[a@(1-r**j) for j in [1,2,3]]
        b=j2/j1-1
        discrepancy=j3/j1-1-b-b*b
        assert np.isclose(discrepancy,w@((r-w@r)**2),atol=1e-12)
        mix.append(dict(model=name,t_s=t,J1_fraction=j1,J2_fraction=j2,J3_fraction=j3,R=1+b,
                        tau_fit_s=-t/np.log(b),variance_indicator=discrepancy))
save('08_extra_probe',mix)
# Prospective stress test. sigma is the SD of a complete area measurement for a SINGLE trace.
# The same no-probe pair is subtracted for t and 2t, so cov(Jt,J2t) = 2*sigma^2.
seed=20261218;N=200000
eps=np.random.default_rng(seed).standard_normal((6,N))
d0=eps[0]-eps[1]
e1=eps[2]-eps[3]-d0
e2=eps[4]-eps[5]-d0
noise=[]
for t in [2.5,5.,7.5,10.,12.5,15.,20.,30.]:
    j1=Js*(-np.expm1(-t/tt));j2=Js*(-np.expm1(-2*t/tt))
    for sigma in [.1,.25,.5,1.,1.5,2.,3.,5.]:
        ratio=(j2+sigma*e2)/(j1+sigma*e1)
        ok=(ratio>1.)&(ratio<2.)
        est=-t/np.log(ratio[ok]-1)
        small,median,big=np.quantile(est,[.025,.5,.975])
        noise.append(dict(t_s=t,t2_s=2*t,sigma_area_nM_s=sigma,valid_fraction=ok.mean(),
        joint_valid_within_20pct=np.count_nonzero(abs(est/tt-1)<=.2)/N,
        valid_q025_s=small,valid_median_s=median,valid_q975_s=big,N=N,seed=seed))
save('09_noise',noise)
info['noise']={'distribution':'independent N(0,sigma^2) for each of six full areas; shared baseline pair',
               'n':N,'seed':seed,'example':[i for i in noise if i['t_s'] in (5,10) and i['sigma_area_nM_s']==1]}
def scalar(o):
    if isinstance(o,np.generic):return o.item()
    raise TypeError

print('Pulse and numerical checks passed.')

# A bridge from equilibrium constraints to an illustrative time-window upper bound.
# The readout c(t) is evaluated at the END of a single constant-force plateau,
# starting at baseline, with no tail, unlike the area test.
def step_factor(f,t):
    M=np.zeros((6,6))
    for i,tc in enumerate([tau(f),.5,.5,1.,10.]):
        M[i,i]=-1/tc;M[i,i-1]=1/tc
    return expm(M*t)[4,5]
def compatible_row(A,h,f):
    x=A[0];r=wt(A,f);d=10*step_factor(f,30)
    q=float(r@h)
    if f==0.:
        assert abs(q-p0)<1e-14
        q=p0  # Exact imposed baseline avoids a signed roundoff residue at zero load.
    return dict(force_pN=f,synthetic_p=bell(f),compatible_p=q,
        Bell_endpoint_30s_nM=d*(bell(f)-p0),bound_endpoint_30s_nM=d*(q-p0),
        equilibrium_increment_bound_nM=10*(q-p0),
        baseline_free_TV_30s_nM=d*.5*sum(abs(r-wt(A,0))),
        unit_step_factor_30s=d/10)
anchor=top(wt(A,0),p0)
Gfine=grid(sub=32);hfine=top(wt(Gfine,0),p0)
rows=[compatible_row(A,anchor,f) for f in np.linspace(0,20,201)]
save('10_fixed_baseline_window',rows)
fine=[compatible_row(Gfine,hfine,f) for f in (0.,6.,10.,12.,20.)]
save('10_fine_check',fine)
# Two independent evaluations of the fixed-baseline maximum, one by LP.
for f in [6.,10.,12.,20.]:
    sol=linprog(-wt(A,f),A_eq=wt(A,0)[None,:],b_eq=np.array([p0]),bounds=(0,1),method='highs')
    assert sol.success and abs(-sol.fun-(wt(A,f)@anchor))<1e-7
    assert 0<=step_factor(f,30)<=1
# A family with EXACTLY the Bell occupancy and the same tau: force-independent
# translated conditional distributions with arbitrary common intrastate fluctuation.
U=np.array([.65,.92,1.08,1.49]);prob=np.array([.15,.45,.2,.2])
dx=K*(m+n)
X=np.r_[U,U+dx];P=np.r_[(1-p0)*prob,p0*prob]
positive=softmax(np.log(P)+ff[:,None]*X/K,axis=1)[:,len(U):].sum(axis=1)
control_error=abs(positive-bell(ff)).max()
assert control_error<1e-12
# The variance-only half-occupancy check is weaker but does not require state labels.
r50=wt(A,F50);X=A[0]
info['bridge']={'compatible_example_max_abs_error':control_error,'base_probability':p0,
    'tilted_variance_at_half_nm2':r50@(X-r50@X)**2,'minimum_variance_at_half_nm2':.25*dx**2,
    'at10':rows[100],'at20':rows[-1],'fine_at10':fine[2],'fine_at20':fine[-1]}
# Turn a fixed-label construction into a dynamical control while retaining the original clock.
base_case=lambda f:wt(A,f)@anchor
info['bridge']['compatible_increments_J5_J10']=[probe(t,tau,base_case) for t in [5.,10.]]
info['bridge']['compatible_order_contrast']=det(tau,base_case)
# Exact simple algebraic example for Fig. 4: three ordered point masses.
for w in [.0,.2,.5,.8,.95]:
    x=np.array([0.,1.,2.]);r=np.array([(1.-w)/2,w,(1.-w)/2])
    optimum=((r*top(r,.5))@(x-r@x))/K
    assert abs(.5/K/optimum-1/(1-w))<1.e-11
# Check selected claims against independent ordinary differential equation calculations.
assert abs(rows[100]['Bell_endpoint_30s_nM']-2.42553378536)<1.e-8
assert abs(info['windows']['residual_at2_pm']-56.92804553)<1.e-5
assert info['windows']['failing_counts']['1.0']==9
assert abs(info['half']['slope_over_matched']-6.14901312841)<1.e-6
assert abs(info['full_area']['estimate_tau']-tt)<1.e-10
assert info['feasible_control_max_error']<1.e-7

print('The fixed-baseline calculation and positive control passed.')

# A solver-independent certificate of a minimax lower bound on the 0.05 pN grid.
# a is nonzero at two grid forces. For 0<=h<=1 and ||a||_1=1,
# ||q-Rh||_infty >= a.q - sum_i max(0,(a.R)_i).
f_witness=np.array([5.75,17.4])
a_witness=np.array([-.5205201365016522,.4794798634983478])
dual=float(a_witness@bell(f_witness)-np.maximum(a_witness@wt(A,f_witness),0.).sum())
assert abs(a_witness).sum()<=1+1.e-15 and abs(dual-mm[2]['min_max_error'])<1e-7
info['dual']={'forces_pN':f_witness.tolist(),'weights':a_witness.tolist(),'error_lower_bound':dual}
# The effect on the 0-20 pN example is conditional on the short-extension PMF.
more=[]
for label,kw in cases:
    G=grid(**kw);hh=top(wt(G,0),p0)
    aa=compatible_row(G,hh,10.);bb=compatible_row(G,hh,20.)
    more.append(dict(scenario=label,bound_10pN_30s_nM=aa['bound_endpoint_30s_nM'],
                     bound_20pN_inf_nM=bb['equilibrium_increment_bound_nM'],
                     threshold_gain_for_1nM=10/bb['equilibrium_increment_bound_nM']))
save('11_fixed_baseline_sensitivity',more)
# Orthogonal design diagnostics. The equilibrium curve and the clock are varied separately.
def endpoint(f,t,ratio=1.,speed=1.,eps=None):
    p=bell(ratio*f);tc=tau(f)/speed
    if eps is not None:
        u=.001*np.exp(m*((1+eps)*min(f,10)+(1-eps)*max(0,f-10)))
        v=.5*np.exp(-n*f);p=u/(u+v);tc=1/(u+v)
    if np.isinf(t):return 10*(p-p0)
    H=np.zeros((6,6))
    for j,delay in enumerate([tc,.5,.5,1.,10.]):
        H[j,j]=-1/delay;H[j,j-1]=1/delay
    return 10*(p-p0)*expm(t*H)[4,5]
design=[]
for family,levels in [('ratio',[.9,1.,1.1]),('speed',[.5,1.,2.]),('eps',[.6,0.,-.6])]:
    for level in levels:
        par={family:level}
        for target in [.5,1.,2.]:
            def root(fun,hi):
                return brentq(fun,0,hi) if fun(hi)>=0 else np.nan
            design.append(dict(family=family,setting=level,target_nM=target,
                force_inf_pN=root(lambda f:endpoint(f,np.inf,**par)-target,20.),
                force_30s_pN=root(lambda f:endpoint(f,30.,**par)-target,20.),
                time_at10_s=root(lambda t:endpoint(10.,t,**par)-target,500.),
                c_10pN_30s_nM=endpoint(10.,30.,**par),c_10pN_inf_nM=endpoint(10.,np.inf,**par)))
save('12_design_windows',design)

print('Dual certificate, support controls and 27 illustrative design rows passed.')

# A second challenge: what if the terminal cAMP reporter saturates?
# R(t)=c/(1+c/Ksat), expressed on the same scale at low c. A downstream
# unit-gain linear reporter conserves the complete area of R as well.
from scipy.integrate import solve_ivp
def nonlinear(seq,clk):
    Ks=np.array([1.,3.,10.,30.])
    y=np.zeros(10)
    for f,duration in seq+[(0,500)]:
        if duration<=0:continue
        def rhs(t,z):
            p,r,g,a,c=z[:5]
            return np.r_[(bell(f)-p0-p)/clk(f),(p-r)/.5,(r-g)/.5,(g-a),(10*a-c)/10,
                         c,c/(1+c/Ks)]
        res=solve_ivp(rhs,[0,duration],y,method='DOP853',rtol=3e-11,atol=1e-12)
        assert res.success
        y=res.y[:,-1]
    assert np.max(abs(y[:5]))<1.e-8
    return y[5:]
zsat=[]
for name,clk,_ in models[:3]:
    oo=[]
    for t in [0.,5.,10.,15.]:
        r1=nonlinear(s+[(10,t)],clk);r2=nonlinear(s[::-1]+[(10,t)],clk)
        assert np.allclose([r1[0],r2[0]],js(t,clk)[:,2],atol=1e-7,rtol=1e-9)
        oo.append(r1-r2)
    a=np.asarray(oo); j=a-a[0]
    for i,Ks in enumerate(['linear',1,3,10,30]):
        r=j[2,i]/j[1,i] if abs(j[1,i])>1e-8 else np.nan
        zsat.append(dict(model=name,Ksat_nM=Ks,contrast0=a[0,i],J5=j[1,i],J10=j[2,i],
            J15=j[3,i],ratio=r,apparent_tau_s=-5/np.log(r-1) if 1<r<2 else np.nan))
save('13_saturating_readout',zsat)
print('Nonlinear stress test passed against the linear limit.')
save('14_translated_states',dict(X0_nm=U,X1_nm=U+dx,conditional_mass=prob))
save('14_translated_curve',dict(force_pN=ff,occupancy=positive,rate_ratio_target=bell(ff)))
(O/'joint_summary.json').write_text(json.dumps(info,indent=2,default=scalar)+'\n',encoding='utf-8')

# Full-support quadrature density. A short-section view is used for Fig. 3e.
rows=[]
for force in [0.,10.,20.]:
    xx,lnw=A
    ww=.5*(np.diff(xx,prepend=xx[0])+np.diff(xx,append=xx[-1]))
    mass=wt(A,force)
    rows.extend((force,x,d,v) for x,d,v in zip(xx,mass/ww,mass))
save('15_density',dict(force_pN=np.array(rows)[:,0],xi_nm=np.array(rows)[:,1],
      density_per_nm=np.array(rows)[:,2],node_mass=np.array(rows)[:,3]))
