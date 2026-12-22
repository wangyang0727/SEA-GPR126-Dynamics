"""Independent audit of the R1 design examples. Run with Python 3.12 and assertions enabled."""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
from pathlib import Path
import csv, hashlib, json, math, platform
import numpy as np
import scipy
from scipy.special import expit, softmax, ndtr, ndtri
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq
from functools import lru_cache

BASE=Path(__file__).resolve().parent
SRC=BASE/"inputs"
DST=BASE/"results"
DST.mkdir(exist_ok=True)
if not __debug__:raise RuntimeError("Enable assertions, without -O.")
def read(name):
    with (SRC/(name+".csv")).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))
def save(name,rows):
    with (DST/(name+".csv")).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        for row in rows:w.writerow({k:format(v,".13g") if isinstance(v,(float,np.floating)) else v for k,v in row.items()})
def close(u,v,tol):
    assert abs(float(u)-float(v))<tol,(u,v,tol)
manifest=read("manifest")
assert len(manifest)==6
for info in manifest:
    data=(SRC/info["file"]).read_bytes()
    assert hashlib.sha256(data).hexdigest()==info["sha256"] and len(data)==int(info["bytes"])
assert manifest[0]["sha256"]=="95a9ef8efeefba0eb03dd86a374ffa13ca9a0057e56e519f09c4b35d513df876"
K=.008314462618*310/.602214076  # pN nm
RT=.008314462618*310           # kJ/mol
p0=1/501; G=10.; m=np.log(1e3)/20; n=.20
fpeak=np.log(.5*n/(.001*m))/(m+n)
def tau(f,speed=1.):
    return 1/(speed*(.001*np.exp(m*f)+.5*np.exp(-n*f)))
def bell(f):
    return float(expit((m+n)*f-np.log(500.)))
def step_fraction(f,t,speed=1.):
    return -np.expm1(-t/tau(f,speed))
@lru_cache(maxsize=65536)
def H(f,t,speed=1.):
    # Last component is the constant unit step. The other five entries are normalized.
    if math.isinf(t):return 1.
    A=np.zeros((6,6))
    for i,d in enumerate([tau(f,speed),.5,.5,1.,10.]):
        A[i,i]=-1/d
        A[i,i-1]=1/d
    return float(expm(t*A)[4,5])
def top(h0,q):
    # Fixed fractional upper tail of the zero-force distribution.
    r=h0[::-1]
    before=np.r_[0.,np.cumsum(r)[:-1]]
    a=np.clip((q-before)/r,0.,1.)[::-1]
    close(h0@a,q,2e-14)
    return a
def build(sub,lo=.5,hi=10.5,bow=0.,linear=0.):
    x0,g0=np.loadtxt(SRC/"01_pmf_1d.csv",skiprows=1,delimiter=",").T
    assert len(x0)==200 and np.all(np.diff(x0)>0)
    knots=np.unique(np.r_[lo,x0[(x0>lo)&(x0<hi)],2.,8.5,hi])
    xx=np.r_[np.linspace(knots[:-1],knots[1:],sub,endpoint=False).T.ravel(),hi]
    dg=np.interp(xx,x0,g0)+bow*np.sin(np.pi*(xx-.5)/10.)+linear*(xx-.5)
    widths=np.diff(xx)
    w=(np.r_[0.,widths]+np.r_[widths,0.])/2
    lw=np.log(w)-dg/RT
    def masses(f):return softmax(lw+xx*f/K)
    probs0=masses(0.)
    h=top(probs0,p0)
    def anchored(f):
        return float(masses(f)@h) if f else p0
    return xx,masses,h,anchored
x,mass,h,U=build(1)
MODEL={"Bell":bell,"PMF_upper_tail":U}
SPEED=(.5,1.,2.)
SIXTY=((6.,60.),(12.,20.))
def full_area(seq,p,speed):
    # Independent propagation of five states plus an area accumulator. Add exact tail.
    z=np.r_[np.zeros(6),1.]
    for f,dur in seq:
        gen=np.zeros((7,7))
        gen[0,0]=-1/tau(f,speed)
        gen[0,6]=(p(f)-p(0))/tau(f,speed)
        for i,d in enumerate([.5,.5,1.,10.],1):
            gen[i,i-1]=1/d;gen[i,i]=-1/d
        gen[5,4]=G
        z=expm(gen*dur)@z
    tail=G*(z[:5]@np.array([tau(0,speed),.5,.5,1.,10.]))
    return z[5]+tail
def exact_d0(p,s):
    return G*step_fraction(6,60,s)*step_fraction(12,20,s)*(
        (p(6)-p(0))*(tau(12,s)-tau(0,s))-(p(12)-p(0))*(tau(6,s)-tau(0,s)))
def exact_j(p,s,t):
    return G*step_fraction(6,60,s)*step_fraction(12,20,s)*(p(12)-p(6))*(tau(10,s)-tau(0,s))*step_fraction(10,t,s)
def ode_hold(f,p,s):
    def ode(t,z):
        return ((p(f)-p(0)-z[0])/tau(f,s),2*(z[0]-z[1]),2*(z[1]-z[2]),z[2]-z[3],(G*z[3]-z[4])/10.)
    sol=solve_ivp(ode,(0,30),np.zeros(5),method="DOP853",atol=1e-13,rtol=1e-11,max_step=.25)
    assert sol.success
    return sol.y[-1,-1]
def crossing(f,tau_mult,plateau,target):
    if plateau<=target:return ""
    return brentq(lambda t:H(f,t,tau_mult)*plateau-target,0.,1000.)
holds=[];pulses=[];dev_ode=[];dev_exact=[]
for model,p in MODEL.items():
    for s in SPEED:
        for f in [6.,10.,12.,20.]:
            plateau=G*(p(f)-p(0))
            c30=H(f,30.,s)*plateau
            half=crossing(f,s,plateau,plateau/2)
            wait=crossing(f,s,plateau,1.)
            dev_ode.append(abs(ode_hold(f,p,s)-c30))
            holds.append(dict(model=model,speed=s,f_pN=f,p_equilibrium=p(f),molecular_tau_s=tau(f,s),
                c_plateau_nM=plateau,c_at30s_nM=c30,t_half_s=half,t_to_1nM_s=wait))
        for t in (0.,5.,10.,15.,20.,30.):
            probe=((10.,t),) if t else ()
            a,b=[full_area(v+probe,p,s) for v in (SIXTY,SIXTY[::-1])]
            if not t:
                d0=a-b;dev_exact.append(abs(d0-exact_d0(p,s)))
            j=a-b-d0
            dev_exact.append(abs(j-exact_j(p,s,t)))
            pulses.append(dict(model=model,speed=s,probe_s=t,area_low_first_nM_s=a,
                area_high_first_nM_s=b,D_nM_s=a-b,J_nM_s=j,J_formula_nM_s=exact_j(p,s,t)))
assert max(dev_ode)<1e-9 and max(dev_exact)<1e-9
save("01_hold_response",holds);save("02_pulse_areas",pulses)
# Recompute primary source-data columns. The reference tables never enter the forward solutions.
original_hold=read("joint_10_fixed_baseline_window")
assert len(original_hold)==201
errors=[]
for r in original_hold:
    f=float(r["force_pN"])
    for field,p in [("Bell_endpoint_30s_nM",bell),("bound_endpoint_30s_nM",U)]:
        errors.append(abs(G*(p(f)-p(0))*H(f,30.)-float(r[field])))
assert max(errors)<1e-9
for r in read("F1_F5_F6_thresholds"):
    if r["family"]!="speed" or float(r["target_nM"])!=1.:continue
    b=next(t for t in holds if t["model"]=="Bell" and t["f_pN"]==10 and t["speed"]==float(r["setting"]))
    for i,j in [("time_at10_s","t_to_1nM_s"),("half_plateau_s","t_half_s"),("c_10pN_30s_nM","c_at30s_nM")]:
        close(r[i],b[j],1e-8)
for ref in read("joint_07_full_area"):
    if ref["model"]=="Bell":
        close(exact_j(bell,1.,float(ref["duration_s"])),ref["J_nM_s"],1e-8)

# Detection of a prespecified contrast and probability of returning the target time.
z=ndtri(.975)
def power(mu,sd):
    return float(ndtr(mu/sd-z)+ndtr(-mu/sd-z))
z80=brentq(lambda u:power(u,1)-.8,0.,10.)
def limits(t,s):
    return tuple(1+np.exp(-t/(v*tau(10,s))) for v in (.8,1.2))
def chance(a,b):
    return (np.arctan((b-.5)/np.sqrt(.75))-np.arctan((a-.5)/np.sqrt(.75)))/np.pi
def interval(j,t,s,sigma,a,b):
    # X=J(t)/(2 sigma), Y=J(2t)/(2 sigma), corr(X,Y)=1/2.
    u=j/(2*sigma)
    v=u*(1+np.exp(-t/tau(10,s)))
    r=np.sqrt(.75)
    def integrand(w):
        y=u+w
        mcond=v+.5*w
        return np.exp(-w*w/2)/np.sqrt(2*np.pi)*abs(ndtr((a*y-mcond)/r)-ndtr((b*y-mcond)/r))
    split=sorted(set([-11.,11.]+[t0 for t0 in [-u-z,-u,-u+z,0.] if -11<t0<11]))
    value=0.;joint=0.
    for low,high in zip(split,split[1:]):
        prob,err=quad(integrand,low,high,epsabs=5e-13,epsrel=1e-11)
        assert err<3e-10
        value+=prob
        if abs(u+(low+high)/2)>z:joint+=prob
    if j==0.:close(value,chance(a,b),1e-10)
    return value,joint
def noise_line(model,p,s,t,sd):
    j=exact_j(p,s,t) if p else 0.
    j2=exact_j(p,s,2*t) if p else 0.
    d=exact_d0(p,s) if p else 0.
    close(j2,j*(1+np.exp(-t/tau(10,s))),1e-11)
    valid=interval(j,t,s,sd,1.,2.)[0]
    accuracy,joint=interval(j,t,s,sd,*limits(t,s))
    assert joint<=accuracy+1e-10<=valid+2e-10 and joint<=power(j,2*sd)+1e-10
    return dict(model=model,speed=s,t_s=t,second_t_s=2*t,sd_area_nM_s=sd,
        tau_reference_s=tau(10,s),D0_nM_s=d,Jt_nM_s=j,J2t_nM_s=j2,
        reject_D0=power(d,np.sqrt(2)*sd),reject_Jt=power(j,2*sd),ratio_valid=valid,
        in_target_unconditional=accuracy,reject_Jt_and_in_target=joint)
close(chance(1.,2.),1/6,1e-12)
curves=[];targets=[]
noisegrid=np.unique(np.round(np.r_[np.geomspace(.001,10.,81),.005,.01,.05,.1,.25,.5,1.,2.,5.],12))
for name,p in [*MODEL.items(),("null",None)]:
    for s in SPEED:
        for t in (5.,15.):
            for sd in noisegrid:curves.append(noise_line(name,p,s,t,sd))
            if not p:continue
            j=exact_j(p,s,t)
            lo,hi=limits(t,s)
            # A single crossing in the reported domain; no universal guarantee assumed.
            sd_hit=brentq(lambda sd:interval(j,t,s,sd,lo,hi)[0]-.8,1e-7,1e3,xtol=1e-13)
            targets.append(dict(model=name,speed=s,t_s=t,two_sided_alpha=.05,desired_probability=.8,
                sd_at_80pct_power_Jt_nM_s=abs(j)/(2*z80),sd_at_80pct_time_hit_nM_s=sd_hit))
save("03_noise_curves",curves)
save("04_noise_targets",targets)
N=200000;seed=20261218
eps=np.random.default_rng(seed).standard_normal((6,N))
e0=eps[0]-eps[1];e1=eps[2]-eps[3]-e0;e2=eps[4]-eps[5]-e0
def mc(j,j2,sd,t,s):
    rr=(j2+sd*e2)/(j+sd*e1)
    low,high=limits(t,s)
    valid=(rr>1.)&(rr<2.)
    hit=(rr>=low)&(rr<=high)
    return float(valid.mean()),float(hit.mean()),float((np.abs(j+sd*e1)>2*sd*z).mean())
oldmc=read("joint_09_noise")
assert len(oldmc)==64
mc_error=[];monte=[]
for row in oldmc:
    t,sd=float(row["t_s"]),float(row["sigma_area_nM_s"])
    v,a,d=mc(exact_j(bell,1,t),exact_j(bell,1,2*t),sd,t,1.)
    close(v,row["valid_fraction"],1e-12)
    close(a,row["joint_valid_within_20pct"],1e-12)
    r=noise_line("Bell",bell,1,t,sd)
    mc_error.extend([abs(v-r["ratio_valid"]),abs(a-r["in_target_unconditional"])])
for r in curves:
    if r["sd_area_nM_s"]!=1:continue
    v,a,d=mc(r["Jt_nM_s"],r["J2t_nM_s"],1.,r["t_s"],r["speed"])
    mc_error.extend([abs(v-r["ratio_valid"]),abs(a-r["in_target_unconditional"]),abs(d-r["reject_Jt"])])
    monte.append(dict(model=r["model"],speed=r["speed"],t_s=r["t_s"],sd_area_nM_s=1,N=N,seed=seed,
        numeric_valid=r["ratio_valid"],MC_valid=v,numeric_in_target=r["in_target_unconditional"],MC_in_target=a,
        numeric_reject_Jt=r["reject_Jt"],MC_reject_Jt=d))
assert max(mc_error)<.005
save("05_monte_carlo_check",monte)

# Optimum over a fixed zero-force fraction, unknown state label and ordered force levels.
# Analytical inequalities in README.md; the force-grid checks are an additional diagnostic.
bounds=[];sens=[];feas=[];extrema=[];reftab=read("joint_11_fixed_baseline_sensitivity")
for sub in [1,16,64]:
    xx,mm,hx,uu=build(sub)
    p=mm(0.); q=mm(20.)
    rise=uu(20)-p0
    mu=q@xx;cut=xx[hx>1e-14][0]
    kl=q@np.log(q/p)
    rev=p0*np.exp(kl)
    assert cut>mu and rev<rise
    close(kl,np.log((q/p)[0])+20*(mu-xx[0])/K,1e-10)
    for field,val in [("bound_20pN_inf_nM",rise*G),("bound_10pN_30s_nM",G*(uu(10)-p0)*H(10.,30.)),
                      ("threshold_gain_for_1nM",1/rise)]:
        close(reftab[[1,16,64].index(sub)][field],val,1e-8)
    if sub==1:
        def best(d,pr=p):
            idx=np.argsort(d/pr)
            return d[idx]@top(pr[idx],p0)
        fs=np.linspace(0,20,81)
        mp=[mm(f) for f in fs]
        for i,f in enumerate(fs):
            for j in range(i+1,len(fs)):
                g=fs[j];d=mp[j]-mp[i]
                high=best(d);low=-best(-d)
                close(high,uu(g)-uu(f),1e-10)
                assert high<=rise+1e-12 and -low<=rev+1e-12
                extrema.append(dict(f1_pN=f,f2_pN=g,max_delta_at_fixed_p0=high,min_delta_at_fixed_p0=low))
    for s in SPEED:
        t0=tau(0,s); tm=tau(fpeak,s);tl=tau(20,s)
        assert tl<t0<tm and 0<fpeak<20
        for dur in (5.,10.,15.,30.,np.inf):
            def leverage(v):return abs(v-t0)*(-np.expm1(-dur/v))
            high=max(leverage(tl),leverage(tm))
            bound=G*rise*high
            assert high>=leverage(tm)-1e-12
            assert high>=np.max(leverage(tau(np.linspace(0,20,2001),s)))-1e-10
            near=G*step_fraction(0,3000,s)*step_fraction(20,3000,s)*rise*leverage(tm)
            close(bound,near,1e-11)
            assert abs(exact_j(uu,s,dur))<=bound+1e-11
            jfixed=G*step_fraction(6,60,s)*step_fraction(12,20,s)*(uu(12)-uu(6))*high
            assert abs(exact_j(uu,s,dur))<=jfixed+1e-10 and jfixed<=bound+1e-10
            bounds.append(dict(grid_subdivisions=sub,grid_nodes=len(xx),p0=p0,cut_nm=cut,mean20_nm=mu,
                KL20_vs_0=kl,max_positive_change=rise,negative_change_upper_bound=rev,speed=s,
                probe_s=dur,tau0_s=t0,tau20_s=tl,tau_peak_s=tm,f_peak_pN=fpeak,
                J_original_pair_nM_s=exact_j(uu,s,dur),max_J_probe_only_nM_s=jfixed,
                max_power_probe_only=power(jfixed,2.),J_abs_sup_nM_s=bound,
                sup_power_at_unit_sd=power(bound,2),necessary_sd_for_80pct_nM_s=bound/(2*z80)))
    # For a given baseline, the target is reachable at equilibrium if G times rise >= 1.
    for f in (10.,20.):
        delta=np.r_[0.,np.cumsum((mm(f)-p)[::-1])]
        base=np.r_[0.,np.cumsum(p[::-1])]
        # Remove repeated cdf nodes if the far tail underflows to the same cumulative mass.
        keep=np.r_[True,np.diff(base)>0.]
        base=base[keep];delta=delta[keep]
        close(base[-1],1.,1e-12)
        close(delta[-1],0.,1e-12)
        delta[-1]=0.;base[-1]=1.
        for t in (30.,np.inf):
            step=H(f,t)
            def envelope(r):return np.interp(r,base,delta)*step
            best_occ=base[np.argmax(delta)]
            assert G*envelope(best_occ)>1.
            low=brentq(lambda r:G*envelope(r)-1.,0.,best_occ,xtol=1e-14)
            high=brentq(lambda r:G*envelope(r)-1.,best_occ,1.,xtol=1e-14)
            close(envelope(p0),(uu(f)-p0)*step,1e-12)
            close(G*envelope(low),1.,1e-10);close(G*envelope(high),1.,1e-10)
            feas.append(dict(grid_subdivisions=sub,f_pN=f,duration_s=t,c_at_ref_nM=G*envelope(p0),
                gain_for_1nM_at_ref_nM=1/envelope(p0),pmin_at_G10=low,pmax_at_G10=high,
                baseline_of_max_response=best_occ,max_c_at_G10_nM=G*envelope(best_occ)))
            for b in np.unique(np.r_[p0,low,high,best_occ,np.geomspace(.0001,.1,121),np.linspace(.1,.999,121)]):
                sens.append(dict(grid_subdivisions=sub,f_pN=f,duration_s=t,baseline=b,
                    gain_for_1nM_nM=1/envelope(b),c_at_G10_nM=G*envelope(b)))
save("06_probe_bound",bounds);save("07_force_pair_grid",extrema)
save("08_gain_baseline",sens);save("09_feasible_ranges",feas)

time_rows=[]
for t in np.linspace(0,90,181):
    for s in SPEED:
        frac=H(10.,t,s)
        time_rows.append(dict(t_s=t,speed=s,normalized=frac,Bell_nM=G*(bell(10.)-p0)*frac,
                              PMF_upper_tail_nM=G*(U(10.)-p0)*frac))
save("10_hold_curves",time_rows)
report=dict(source_sha256_checked=len(manifest),reference_hold_nodes=len(original_hold),
            max_30s_vs_R1_nM=max(errors),max_hold_vs_DOP853_nM=max(dev_ode),
            max_full_area_vs_formula_nM_s=max(dev_exact),exact_seed_R1_MC_rows=len(oldmc),
            max_abs_probability_MC_vs_integral=max(mc_error),N=N,seed=seed,
            force_pairs_verified=len(extrema),K_pN_nm=K,z80=z80,J_over_sd_for_80pct_power=2*z80,
            null_valid=chance(1.,2.),null_hit_15s=chance(*limits(15.,1.)))
# Independent recreation of all 27 reference/design rows, including a counterfactual
# test that retains the relaxation time only, at each force, for the tail scenario.
def variant(f,family,a):
    if family=="ratio":return expit((m+n)*f*a-np.log(500.)),1.
    if family=="speed":return bell(f),a
    assert family=="eps"
    uf=.001*np.exp(m*((1+a)*min(f,10.)+(1-a)*max(0.,f-10.)))
    vf=.5*np.exp(-n*f)
    return uf/(uf+vf),(uf+vf)*tau(f)
def design_output(f,fam,a,t,anchored):
    p,s=variant(f,fam,a)
    return G*((U(f) if anchored else p)-p0)*H(f,t,s)
variants=[];maps=[];d_error=[]
for row in read("F1_F5_F6_thresholds"):
    fam,a,ct=row['family'],float(row['setting']),float(row['target_nM'])
    def out(f,t,cap=False):return design_output(f,fam,a,t,cap)
    def force(t):
        base=0.
        for test in [10.,20.]:
            if out(test,t)>ct:return brentq(lambda f:out(f,t)-ct,base,test)
            base=test
        return ""
    p,s=variant(10.,fam,a)
    c=out(10.,np.inf);cc=out(10.,np.inf,True)
    r=dict(force_inf_pN=force(np.inf),force_30s_pN=force(30.),
           time_at10_s=crossing(10.,s,c,ct),c_10pN_30s_nM=out(10.,30.),c_10pN_inf_nM=c,
           half_plateau_s=crossing(10.,s,c,c/2),tau_10_s=tau(10.,s))
    for key,value in r.items():
        if value=="":assert row[key]==""
        else:d_error.append(abs(value-float(row[key])))
    variants.append(dict(family=fam,setting=a,target_nM=ct,**r,
        tail_with_same_tau_10pN_inf_nM=cc,tail_with_same_tau_10pN_30s_nM=out(10.,30.,True),
        tail_half_s=crossing(10.,s,cc,cc/2),tail_time_at_10_s=crossing(10.,s,cc,ct)))
    if ct==1.:
        for f in np.linspace(0.,20.,201):
            p,sf=variant(f,fam,a)
            cp=out(f,np.inf);cq=out(f,np.inf,True)
            maps.append(dict(family=fam,setting=a,f_pN=f,tau_s=tau(f,sf),candidate_plateau_nM=cp,
                 tail_plateau_nM=cq,candidate_30_nM=out(f,30.),tail_30_nM=out(f,30.,True),
                 half_time_both_s=crossing(f,sf,cq,cq/2) if f else "",
                 candidate_time_to_1_s=crossing(f,sf,cp,1.),tail_time_to_1_s=crossing(f,sf,cq,1.)))
assert max(d_error)<1e-8 and len(variants)==27
assert all(r['tail_time_to_1_s']=="" for r in maps)
save("12_design_comparison",variants);save("13_design_force_grid",maps)
report.update(design_rows=len(variants),max_abs_design_vs_R1_in_reported_units=max(d_error))
# Profile and support changes follow the archived R1 sensitivity scenarios.
cases=[dict(sub=1),dict(sub=16),dict(sub=64),dict(sub=1,lo=.4),dict(sub=1,lo=.6),
       dict(sub=1,hi=9.),dict(sub=1,bow=5.),dict(sub=1,bow=-5.),dict(sub=1,linear=1.),
       dict(sub=1,linear=-1.)]
robustness=[]
for ref,settings in zip(reftab,cases,strict=True):
    xx,mm,hh,uu=build(**settings)
    p=mm(0.);q=mm(20.)
    cut=xx[hh>1e-14][0];mu=q@xx;kl=q@np.log(q/p)
    pos=uu(20)-p0; neg=p0*np.exp(kl)
    assert cut>mu and pos>neg
    for field,val in [("bound_20pN_inf_nM",pos*G),("bound_10pN_30s_nM",G*(uu(10)-p0)*H(10.,30.)),
                      ("threshold_gain_for_1nM",1/pos)]:close(ref[field],val,1e-8)
    bound=G*pos*(tau(fpeak)-tau(0.))
    j15=exact_j(uu,1.,15.)
    acc=interval(j15,15.,1.,1.,*limits(15.,1.))[0]
    robustness.append(dict(case=ref["scenario"],cut_nm=cut,mean20_nm=mu,negative_upper=neg,
        positive_max=pos,c10_30_nM=G*(uu(10)-p0)*H(10.,30.),c20_inf_nM=G*pos,
        J15_nM_s=j15,power_J15=power(j15,2.),target_hit_15_30=acc,all_protocol_sup_nM_s=bound,
        sup_power_at_unit_sd=power(bound,2.)))
save("14_profile_sensitivity",robustness)
report.update(support_and_profile_cases=len(robustness))
# Same first-two duration (80 s) and dose (600 pN s) witnesses, no claim of optimisation.
# Compare their independently propagated areas against the J formula.
witness=[];witness_error=[]
for pair in [(6.,12.),(1.,20.),(0.,20.)]:
    a,b=pair
    d1=(b*80-600)/(b-a);d2=80-d1
    close(a*d1+b*d2,600.,1e-10)
    assert d1>0 and d2>0
    seq=((a,d1),(b,d2))
    d=full_area(seq,U,1.)-full_area(seq[::-1],U,1.)
    for f3 in (10.,fpeak):
        for t in [15.,30.,np.inf]:
            val=G*step_fraction(a,d1)*step_fraction(b,d2)*(U(b)-U(a))*(tau(f3)-tau(0))*step_fraction(f3,t)
            if np.isfinite(t):
                tail=((f3,t),)
                direct=full_area(seq+tail,U,1.)-full_area(seq[::-1]+tail,U,1.)-d
                witness_error.append(abs(val-direct))
            bnd=next(r["J_abs_sup_nM_s"] for r in bounds if r["grid_subdivisions"]==1 and r["speed"]==1 and r["probe_s"]==t)
            assert val<=bnd+1e-11
            witness.append(dict(a_pN=a,da_s=d1,b_pN=b,db_s=d2,first_duration_s=d1+d2,first_dose_pN_s=a*d1+b*d2,
                probe_pN=f3,probe_s=t,D0_nM_s=d,J_nM_s=val,unit_sd_power_J=power(val,2),
                fraction_of_unrestricted_bound_at_t=val/bnd))
assert max(witness_error)<1e-9
save("15_fixed_dose_examples",witness)
# Solve the assignment problem directly on selected force pairs, without the score ordering.
from scipy.optimize import linprog
base=mass(0.)
lp_checks=[]
for a,b in [(0.,20.),(1.,20.),(6.,12.),(0.,10.),(10.,20.),(17.,19.)]:
    delta=mass(b)-mass(a)
    for sign in [-1,1]:
        def lp():
            scale=1e6 # Keep small probability masses above the solver drop tolerance.
            ans=linprog(-sign*delta*scale,A_eq=np.array([base*scale]),b_eq=np.array([p0*scale]),bounds=(0.,1.),
                        method='highs',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
            assert ans.success
            return delta@ans.x,base@ans.x
        opt,bas=lp()
        ex=next(r for r in extrema if r["f1_pN"]==a and r["f2_pN"]==b)
        sort_bound=ex["max_delta_at_fixed_p0" if sign==1 else "min_delta_at_fixed_p0"]
        close(bas,p0,1e-8);close(opt,sort_bound,1e-8)
        lp_checks.append(dict(a_pN=a,b_pN=b,objective="max" if sign==1 else "min",LP=opt,
            sorted_value=sort_bound,abs_error=abs(sort_bound-opt),baseline_error=abs(bas-p0)))
save("16_LP_verification",lp_checks)
report.update(max_dose_example_area_error=max(witness_error),max_LP_error=max(z["abs_error"] for z in lp_checks))
(DST/"11_checks.json").write_text(json.dumps(report,indent=2,ensure_ascii=False)+"\n",encoding="utf8",newline="\n")
print(json.dumps(report,indent=2))
print("All numerical checks passed.")



