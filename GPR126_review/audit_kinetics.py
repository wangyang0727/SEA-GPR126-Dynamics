"""Independent read-only audit of both GPR126 drafts. Python 3.10+, NumPy, SciPy.
Usage: python -B audit_kinetics.py [--project PATH_TO_GPR126_latex_manuscript]
No project modules imported. If source files are absent, just compute model tables.
"""
from pathlib import Path
import csv,json,argparse,math,hashlib,platform
from functools import lru_cache
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.special import expit
from scipy.signal import savgol_filter
from numpy.testing import assert_allclose as same

PATH=Path(__file__).resolve().parent
CL=argparse.ArgumentParser(description=__doc__)
CL.add_argument("--project",type=Path,default=PATH.parent)
CL.add_argument("--output",type=Path,default=PATH/"results")
ARG=CL.parse_args()
PROJECT=ARG.project.resolve()
CP=PROJECT/"Communications_Physics_20261215"
SRC=CP/"source_data"
INP=CP/"analysis"/"inputs"
OUT=ARG.output
OUT.mkdir(parents=True,exist_ok=True)
m=math.log(1000.)/20.
n=.2
u0=.001
v0=.5
C=10.
b0=u0/(u0+v0)
T0=1/(u0+v0)
clocks=(.5,.5,1.,10.)
L=(6.,60.)
H=(12.,20.)
plan=[("ratio",.9),("ratio",1.),("ratio",1.1),("speed",.5),("speed",1.),("speed",2.),
      ("piecewise",.6),("piecewise",0.),("piecewise",-.6)]
ref=("ratio",1.)
regimes=[.5,1.,2.]
verified={}
def output(name,head,rows):
    with (OUT/name).open("w",newline="",encoding="utf-8-sig") as h:
        w=csv.writer(h,lineterminator="\n")
        w.writerow(head.split())
        for a in rows:
            w.writerow(["not_reached" if isinstance(v,float) and math.isnan(v) else
                        format(v,'.12g') if isinstance(v,float) else v for v in a])
def records(p):
    with p.open(encoding="utf-8-sig",newline="") as stream:return list(csv.DictReader(stream))

def state(f,family,value):
    # Return p_inf, tau in seconds. f is the imposed single-receptor tension in pN.
    u=u0*np.exp(m*f); v=v0*np.exp(-n*f)
    ps=u/(u+v); tau=1/(u+v)
    if family=="ratio":
        # log-odds slope perturbation at unchanged total rate and zero-force reference.
        return expit(math.log(u0/v0)+value*(m+n)*f),tau
    if family=="speed":
        return ps,tau/value
    if family=="clock":return ps,tau*0+T0
    if family=="affine":return ps,T0+8*(ps-b0)
    if family=="piecewise":u*=np.exp(m*value*np.minimum(f,20-f))
    elif family=="prefactor":u*=value
    elif family=="distance":u=u0*np.exp(m*f*value)
    elif family=="upper":u=u0*np.exp(m*(np.minimum(f,10)+value*np.maximum(f-10,0)))
    elif family=="lower":u=u0*np.exp(m*(10+value*np.minimum(f-10,0)+np.maximum(f-10,0)))
    else:raise ValueError(family)
    return u/(u+v),1/(u+v)
@lru_cache(maxsize=262144)
def fraction(t,tau):
    if math.isinf(t):return 1.
    if t==0:return 0.
    # Deviation of five step responses from their steady states.
    k=1/np.array([tau,*clocks])
    A=np.diag(-k)+np.diag(k[1:],-1)
    return 1.-(expm(t*A)@np.ones(5))[-1]
def conc(f,t,pa,folded=False):
    p,tau=state(f,*pa);base=0 if folded else state(0,*pa)[0]
    return C*(p-base)*fraction(t,float(tau))
def fcut(t,cp,pa):
    # All selected examples are checked for a unique threshold crossing on the declared grid.
    if conc(20,t,pa)<cp:return np.nan
    return brentq(lambda f:conc(f,t,pa)-cp,0.,20.,xtol=1e-11)
def tcut(f,cp,pa):
    if conc(f,np.inf,pa)<=cp:return np.nan
    return brentq(lambda t:conc(f,t,pa)-cp,0,5000,xtol=1e-10)
def trajectory(segments,pa,folded=False,include_recovery=False):
    # Independent integration in physical variables p, a_R, a_G, a_A, c (nM), area (nM s).
    pb=0 if folded else state(0,*pa)[0]
    v=np.array([pb,0.,0.,0.,0.,0.])
    for f,d in list(segments)+([(0,500)] if include_recovery else []):
        p,tau=state(f,*pa)
        def rhs(t,z):
            return [(p-z[0])/tau,(z[0]-pb-z[1])/.5,(z[1]-z[2])/.5,(z[2]-z[3]),(10.*z[3]-z[4])/10.,z[4]]
        sol=solve_ivp(rhs,(0,d),v,method='DOP853',rtol=2e-11,atol=1e-13)
        assert sol.success
        v=sol.y[:,-1]
    return v
def area(segments,pa):
    pb,t0=state(0,*pa)
    d=total=0.
    for f,hold in segments:
        p,tau=state(f,*pa);h=-np.expm1(-hold/tau)
        q=p-pb
        total+=q*hold+(d-q)*tau*h
        d=d+(q-d)*h
    return C*(total+d*t0)
def delta_analytic(pa,t=0.):
    pb,t0=state(0,*pa)
    p1,t1=state(L[0],*pa);p2,t2=state(H[0],*pa);p3,t3=state(10.,*pa)
    h1,h2,h3=[-np.expm1(-x/y) for x,y in [(L[1],t1),(H[1],t2),(t,t3)]]
    return C*h1*h2*((p1-pb)*(t2-t0)-(p2-pb)*(t1-t0)+(p2-p1)*(t3-t0)*h3)

def checks():
    windows=[];comp=[];pulses=[];curve=[];aligned=[];rerr=[];aerr=[];old_err=[]
    fs=np.linspace(0,20,1001)
    for pa in plan:
        p,tau=state(fs,*pa);uf=p/tau;vr=(1-p)/tau
        assert np.all(np.diff(uf)>0) and np.all(np.diff(vr)<0)
        same(p[0],b0,atol=1e-13);same(tau[0],T0/(pa[1] if pa[0]=='speed' else 1.),atol=1e-13)
        if pa[0]=="ratio":same(tau,state(fs,*ref)[1],atol=1e-13)
        if pa[0]=="speed":same(p,state(fs,*ref)[0],atol=1e-13)
        if pa[0]=="piecewise":same([uf[0],uf[-1]],[u0,1.],atol=1e-13)
        c10=conc(10,30,pa); plateau=conc(10,np.inf,pa)
        t50=tcut(10,.5*plateau,pa)
        derived=brentq(lambda f:state(f,*pa)[0]-.5,0,20)
        for threshold in regimes:
            F=fcut(30,threshold,pa);Fs=fcut(np.inf,threshold,pa);T=tcut(10.,threshold,pa)
            windows.append([*pa,threshold,Fs,F,T,c10,plateau,t50,state(10,*pa)[1],derived])
            for ft,dt,value in [(10,30,c10),(F,30,threshold),(10,t50,.5*plateau),(10,T,threshold)]:
                if not np.isfinite(dt):
                    assert plateau<=threshold
                    continue
                rerr.append(abs(trajectory([(ft,dt)],pa)[4]-value))
            same(conc(Fs,np.inf,pa),threshold,atol=2.e-10)
        for x in np.linspace(0,20,201):
            pi,ti=state(x,*pa)
            cp=conc(x,np.inf,pa)
            curve.append([*pa,x,pi/ti,(1-pi)/ti,pi,ti,cp,conc(x,30,pa),tcut(x,1.,pa),tcut(x,.5*cp,pa) if x>0 else "undefined"])
        for sec in np.geomspace(0.1,1000,121):
            aligned.append([*pa,sec,fcut(sec,1.,pa),conc(10,sec,pa),conc(10,sec,pa)/plateau])
    for pa in plan+[('clock',1.),('affine',1.)]:
        vals=[];ac=[]
        for dur in [0.,5.,10.,30.]:
            post=[(10.,dur)] if dur>0 else []
            areas=[area(v+post,pa) for v in ([L,H],[H,L])]
            contrast=areas[0]-areas[1]
            vals.append(contrast);ac.append(areas)
            same(contrast,delta_analytic(pa,dur),atol=1e-10)
            if dur in (0,5,10):
                for v,ans in zip(([L,H],[H,L]),areas):
                    aerr.append(abs(trajectory(v+post,pa,include_recovery=True)[5]-ans))
        J5,J10,J30=np.array(vals[1:])-vals[0]
        ratio=J10/J5 if abs(J5)>1e-9 else np.nan
        est=-5/np.log(ratio-1.) if np.isfinite(ratio) else np.nan
        if np.isfinite(est):same(est,state(10,*pa)[1],rtol=1e-9)
        else: assert pa[0]=='clock'
        pulses.append([*pa,*ac[0],*[0. if abs(z)<1e-10 else z for z in (vals[0],J5,J10,J30)],ratio if np.isfinite(ratio) else "undefined",est if np.isfinite(est) else "undefined",state(10.,*pa)[1]])
    for typ,levels in [('piecewise',[.6,0,-.6]),('lower',[.4,1.,1.6]),('upper',[.4,1.,1.6]),('prefactor',[.1,1.,10.]),('distance',[.7,1.,1.3])]:
        for factor in levels:
            for f in (5.,10.,15.,20.):
                pa=typ,factor; p,tau=state(f,*pa)
                orig=conc(f,30.,pa,True);new=conc(f,30.,pa)
                old_err.append(abs(trajectory([(f,30.)],pa,True)[4]-orig))
                old_err.append(abs(trajectory([(f,30.)],pa)[4]-new))
                comp.append([*pa,f,state(0.,*pa)[0],p,tau,orig,new])
    assert max(rerr+old_err)<1e-8 and max(aerr)<1e-7
    for a in plan:
        for t in (30.,np.inf):
            for c in regimes:assert np.count_nonzero(np.diff(np.array([conc(f,t,a)>=c for f in np.linspace(0,20,401)],int)))==1
    output('windows.csv','family setting target_nM F_inf_pN F_30s_pN T_10pN_s dC_10pN_30s_nM dC_10pN_inf_nM half_plateau_time_10pN_s tau_at_10pN_s equal_occupancy_force_pN',windows)
    output('force_scan.csv','family setting force_pN ku_per_s kr_per_s p_eq tau_s dC_inf_nM dC_30s_nM T_for_1nM_s half_plateau_time_s',curve)
    output('window_contours.csv','family setting time_s F_for_1nM_pN dC_10pN_nM fraction_of_own_plateau',aligned)
    output('pulse_order.csv','family setting low_first_nM_s high_first_nM_s A_LH_minus_A_HL_nM_s J5_nM_s J10_nM_s J30_nM_s ratio_J10_J5 recovered_tau_s assigned_tau_s',pulses)
    output('baselines.csv','family setting force_pN p_baseline p_eq tau_s C_30s_folded_nM dC_30s_equilibrium_nM',comp)
    verified['hold_max_abs_error_nM']=float(max(rerr+old_err));verified['full_area_max_abs_error_nM_s']=float(max(aerr))
    verified['numerical_checks']={'hold':len(rerr)+len(old_err),'area':len(aerr),'target_rows':len(windows)}
    return windows,pulses

def bridge_checks():
    # One-force equality of log-rate fits changes if the zero-force reference changes.
    # Write each alternative explicitly instead of relying on the 10-pN identity alone.
    rows=[]; hold=10.
    for r in [.1,1.,10.]:
        b=m-np.log(r)/hold
        def model(f,t,r=r,b=b,folded=False):
            u=u0*r*np.exp(b*f);v=v0*np.exp(-n*f)
            return C*(u/(u+v)-(0. if folded else u0*r/(u0*r+v0)))*fraction(t,1/(u+v))
        same(r*u0*np.exp(b*hold),u0*np.exp(m*hold),atol=1e-12)
        row=[r*u0,b,u0*r*np.exp(hold*b),u0*r/(u0*r+v0),
             model(hold,30,folded=True),*[model(f,30) for f in (5.,10.,15.)]]
        same(row[4],conc(10.,30.,ref,True),atol=1e-12)
        rows.append(row)
    output('matched_at_10pN.csv','ku0_per_s slope_per_pN ku_at_10pN_per_s p_baseline folded_10_30_nM dC_5_30_nM dC_10_30_nM dC_15_30_nM',rows)
    # Local structural identifiability for two observation times (calibrated downstream).
    # Independent central differences for d/d ln ku0 and d/d ln xu.
    def y(bu,bx,t,folded):
        k=u0*np.exp(bu);u=k*np.exp(hold*m*np.exp(bx));v=v0*np.exp(-n*hold)
        return C*(u/(u+v)-(0 if folded else k/(k+v0)))*fraction(t,1./(u+v))
    mats=[]
    for folded in [True,False]:
        d=1.e-5
        jac=[]
        for t in (10.,30.):
            j1=(y(d,0,t,folded)-y(-d,0,t,folded))/(2*d)
            j2=(y(0,d,t,folded)-y(0,-d,t,folded))/(2*d)
            extra=0 if folded else C*fraction(t,state(hold,*ref)[1])*b0*(1-b0)
            same(j2,m*hold*(j1+extra),atol=1e-8,rtol=1e-8)
            jac.append([float(j1),float(j2)])
        mats.append({'folded_start':folded,'J_nM':jac,'svd_nM':np.linalg.svd(jac,compute_uv=False).tolist()})
    assert mats[0]['svd_nM'][1]<1e-7 and mats[1]['svd_nM'][1]>1e-5
    verified['local_sensitivity_10pN_10_and_30s_log_parameters']=mats

    # For a common factor s multiplying both rates at every force,
    # the complete order contrast is proportional to (1-exp(-a*s))*(1-exp(-b*s))/s.
    pL,tL=state(L[0],*ref);pH,tH=state(H[0],*ref)
    a=L[1]/tL;b=H[1]/tH
    K=C*((pL-b0)*(tH-T0)-(pH-b0)*(tL-T0))
    def D(s):return K*np.expm1(-a*s)*np.expm1(-b*s)/s
    def stat(s):return a*s/np.expm1(a*s)+b*s/np.expm1(b*s)-1
    peak=brentq(stat,.001,10.)
    assert abs(stat(peak))<1e-10 and abs(K)>1e-8
    sweep=[];errs=[]
    for s in sorted(set(np.geomspace(.01,10.,181).tolist()+[.5,1.,2.,peak])):
        pa='speed',s
        calc=area([L,H],pa)-area([H,L],pa)
        errs.append(abs(D(s)-calc))
        sweep.append([s,calc,abs(calc),tcut(10.,1.,pa),state(10.,*pa)[1],stat(s)])
    assert max(errs)<1e-8
    assert max(q[2] for q in sweep)==next(q[2] for q in sweep if q[0]==peak)
    output('speed_scan.csv','scale A_LH_minus_A_HL_nM_s abs_contrast_nM_s T_10pN_for_1nM_s tau_10pN_s logarithmic_derivative',sweep)
    verified['specific_pulse_optimum']={'a':a,'b':b,'K_nM_s':K,'s_opt':peak,'D_nM_s':D(peak),'max_formula_error_nM_s':max(errs),'T_1nM_10pN_s':tcut(10.,1.,('speed',peak))}
    # A common third hold predicts a new duration, which is not used in the two-point ratio.
    predict=[]
    for pa in plan+[('affine',1.)]:
        vals=[]
        for t in (0,5,10,30):
            pair=[S+([(10.,float(t))] if t else []) for S in [[L,H],[H,L]]]
            vals.append(area(pair[0],pa)-area(pair[1],pa))
        j5,j10,j30=np.array(vals[1:])-vals[0]
        z=j10/j5-1.
        pred=j5*sum(z**i for i in range(6))
        err=abs(pred-j30)
        assert err<1e-8
        predict.append([*pa,z,pred,j30,err])
    output('probe_prediction.csv','family setting exp_minus5_over_tau predicted_J30_nM_s direct_J30_nM_s error_nM_s',predict)
    verified['third_probe_prediction_max_error_nM_s']=max(v[-1] for v in predict)
    # Verify a model with many time constants against direct step propagation for the 1 nM lines.
    crows=records(OUT/'window_contours.csv')
    diffs=[]
    for row in crows:
        pa=row['family'],float(row['setting'])
        t=float(row['time_s'])
        if row['F_for_1nM_pN']=='not_reached':
            assert conc(20.,t,pa)<1.
        else:
            diffs.append(abs(conc(float(row['F_for_1nM_pN']),t,pa)-1.))
    assert max(diffs)<1e-8
    verified['contour_validation']={'rows':len(crows),'finite_rows':len(diffs),'max_error_nM':max(diffs)}

def sources():
    # Check original file hashes; no trajectory-level reanalysis is possible from these summaries.
    rows=records(INP/'manifest.csv')
    for r in rows:assert hashlib.sha256((INP/r['filename']).read_bytes()).hexdigest()==r['sha256']
    verified['historical_input_files_hash_matched']=len(rows)
    files=[PROJECT/'main.pdf',PROJECT/'supplement.pdf',PROJECT/'supplement_ii.pdf', *sorted((CP/'exports').glob('*.pdf'))]
    verified['reviewed_pdfs']={q.relative_to(PROJECT).as_posix():hashlib.sha256(q.read_bytes()).hexdigest() for q in files if q.is_file()}
    verified['pdf_hashes_recorded']=len(verified['reviewed_pdfs'])
    def col(rows,key):return np.array([float(q[key]) for q in rows])
    oerr=[]
    for q in records(PROJECT/'data/piecewise_bell_figure3/selected_metrics.csv'):
        pa='piecewise',{'Bell':0.,'k1>k2':.6,'k1<k2':-.6}[q['case']]
        oerr.append(abs(float(q['cAMP_30s_nM'])-conc(float(q['force_pN']),30.,pa,True)))
    for q in records(PROJECT/'data/continuous_figure4_common_upper/metrics.csv'):
        pa={'A':'distance','B':'upper','C':'lower'}[q['group']],float(q['multiplier'])
        if float(q['time_s'])==30.:
            oerr.append(abs(float(q['cAMP_nM'])-conc(float(q['force_pN']),30.,pa,True)))
    er=[]
    for q in records(SRC/'S6_bell_controls.csv'):
        pa={'matched':'piecewise'}.get(q['family'],q['family']),float(q['factor'])
        er.append(abs(float(q['cAMP_30s_nM'])-conc(float(q['f_pN']),30.,pa,True)))
    assert max(er+oerr)<1e-7
    verified['comparison_with_prior_data']={'Newton_points':len(oerr),'Newton_max_abs_error_nM':max(oerr),'CP_S6_points':len(er),'CP_S6_max_abs_error_nM':max(er)}
    rows=records(SRC/'F5_traces.csv');original=[]
    for typ in ('both','clock','affine'):
        pa=ref if typ=='both' else (typ,1.)
        for k,P in [('LH',[L,H]),('HL',[H,L])]:
            mark=[q for q in rows if q['model']==typ and q['order']==k]
            pts=col(mark,'cAMP_nM')
            off=next(q for q in mark if float(q['t_s'])==80.)
            raw=trajectory(P,pa)
            same([raw[4],raw[5]],[float(off['cAMP_nM']),float(off['area_c_nMs'])],atol=1e-7)
            full=area(P,pa)
            if typ=='both':
                original.append([k,float(max(pts)),float(raw[5]),float(full-raw[5]),float(full)])
    verified['pulse_peak_area80_tail_total']=original
    assert (PROJECT/'data/continuous_figures56/history_metrics.csv').read_bytes()==(INP/'history_metrics.csv').read_bytes()
    pa_rows=records(SRC/'F2_pair_means.csv')
    dq=col(pa_rows,'Q_A')-col(pa_rows,'Q_B');db=col(pa_rows,'fb_A')-col(pa_rows,'fb_B')
    dx=col(pa_rows,'xi_B')-col(pa_rows,'xi_A')
    same([len(dq),np.median(dq),np.median(db),min(dx),max(dx)],[12,.2422,.1763,.012,.098])
    assert np.all(dq>0) and np.all(db>0)
    l=col(pa_rows,'centre_nm')>=4.8
    longshort=[]
    for field in ('xi','Q','fb'):
        longshort.append(float(min(col(pa_rows,field+'_A')[l])-max(col(pa_rows,field+'_B')[~l])))
    same(longshort,[2.758,.0725,.0746])
    shifts=[q for q in records(SRC/'F1_perturbation.csv') if float(q['factor'])==2]
    geom={}
    for k in ['fractional_drop_compliance','fractional_drop_local_variance']:
        v=100*col(shifts,k)
        geom[k]=[float(v.min()),float(v.max())]
    verified['structure_from_summaries']={'n_pairs':len(dq),'medians':[float(np.median(z)) for z in (dq,db)],
            'min_max_B_minus_A_nm':[float(min(dx)),float(max(dx))],'minimum_long_A_minus_short_B':longshort,
            'network_percent_ranges':geom}
    pm=records(INP/'01_pmf_1d.csv')
    x,g=col(pm,'xi_nm'),col(pm,'G_kJ_mol');ef=(x>=.5)&(x<=10.5)
    RT=.008314462618*310
    same(np.diff(x),.053)
    smooth=np.gradient(np.convolve(g,np.ones(7)/7,'same'),.053)[ef]/RT
    sg=savgol_filter(g,9,3,deriv=1,delta=.053)[ef]/RT
    raw=np.gradient(g,.053)[ef]/RT
    peaks=[float(np.max(abs(u))) for u in [raw,sg,smooth]]
    same(np.round(peaks,1),[38.3,32.8,26.0])
    gb=records(INP/'02_pmf_bootstrap_200.csv')
    pts={float(r['xi_nm']):np.array([float(r['rep'+str(k)]) for k in range(200)]) for r in gb}
    seg=abs(pts[2]-pts[1.5])/.5/RT
    same([seg.mean(),seg.std(ddof=1)],[21.247903965,.37487314],rtol=1e-7)
    win=records(INP/'04_window_table.csv')
    r=[r for r in win if float(r['centre_nm'])==2.][0]
    weight=np.exp(-(g[ef]+500*(x[ef]-2.)**2)/RT)
    residual=1e3*(np.average(x[ef],weights=weight)-float(r['mean_xi_nm']))
    same(residual,56.92804553)
    chi=1000./RT
    d=np.diff(col(win,'mean_xi_nm'));sp=np.diff(col(win,'centre_nm'));sd=col(win,'sd_nm')
    u=abs(d)/np.sqrt(2*(sd[1:]**2+sd[:-1]**2)+d*d)
    flagged=(4*u*np.arctanh(u) > chi*d*sp)
    assert len(flagged)==113 and flagged.sum()==9
    median_force=np.median(col(records(INP/'11b_smd_per_trajectory.csv'),'F_peak_smoothed_pN'))
    same(median_force,336.5515)
    sp=next(r for r in records(SRC/'S5_support_controls.csv') if float(r['left_nm'])==.5 and float(r['right_nm'])==10.5)
    verified['energy_from_summaries']={'peak_gradients_kBT_per_nm':peaks,'paired_interval_mean_sd_kBT_per_nm':[float(seg.mean()),float(seg.std(ddof=1))],
      'pmf_rise_0.5_10.5_kJ_per_mol':float(np.diff(np.interp([.5,10.5],x,g))[0]), 'residual_2nm_pm':float(residual),
      'flagged_adjacent_pairs':int(flagged.sum()),'median_peak_force_pN':float(median_force),
      'conditioning_table':{k:float(sp[k]) for k in ('force_pN','short','middle','long','half_enrichment')}}
    # Independent tilt calculation. Half occupancy bound by constrained LP, not median rule.
    from scipy.optimize import linprog
    CE=.602214076; kBT=RT/CE
    def probe_interval(lo,hi):
        grid=np.r_[lo,x[(x>lo)&(x<hi)],hi]
        trap=np.diff(grid)/2
        weight=np.r_[trap,0.]+np.r_[0.,trap]
        return grid,np.interp(grid,x,g),weight
    bound_checks=[]
    for support in [10.5,9.]:
        intervals=[probe_interval(a,b) for a,b in ((.5,2.),(2.,8.5),(8.5,support))]
        ext=np.concatenate([q[0] for q in intervals])
        energy=np.concatenate([q[1] for q in intervals])
        wt=np.concatenate([q[2] for q in intervals])
        group=np.concatenate([np.full(len(q[0]),j) for j,q in enumerate(intervals)])
        def eval_at(force):
            l=(CE*ext*force-energy)/RT
            m=wt*np.exp(l-l.max());m=m/m.sum()
            z=np.bincount(group,weights=m)
            return z[2]/(z[2]+z[0]),m,z
        root=brentq(lambda force:eval_at(force)[0]-.5,25.,48.,xtol=1e-12)
        ratio,mass,z=eval_at(root)
        dx=1.e-5
        deriv=(eval_at(root+dx)[0]-eval_at(root-dx)[0])/(2*dx)
        grad=mass*(ext-ext@mass)/kBT
        bound=linprog(-grad,A_eq=mass[None,:],b_eq=[.5],bounds=(0.,1.),method='highs',
                      options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
        assert bound.success
        half=-float(bound.fun)
        record={'right_nm':support,'force_pN':float(root),'short':float(z[0]),'middle':float(z[1]),
                'long':float(z[2]),'cond_slope_per_pN':float(deriv),'full_slope_bound_per_pN':float(grad[grad>0].sum()),
                'half_bound_per_pN':half,'half_enrichment':float(deriv/half)}
        saved=next(r for r in records(SRC/'S5_support_controls.csv') if float(r['left_nm'])==.5 and float(r['right_nm'])==support)
        for key,value in record.items():same(value,float(saved[key]),rtol=1e-7,atol=1e-8)
        bound_checks.append(record)
    verified['tilt_bounds_linear_programming']=bound_checks

    # Quantitative panels in the review use the same numerical sources as the manuscript.
    gp=records(SRC/'F3_profile.csv')
    same(col(gp,'xi_nm'),x[ef],atol=1.e-10)
    same(col(gp,'smooth_abs_kBT_nm'),abs(smooth),atol=1.e-7)
    same(col(gp,'relative_G_kJ_mol'),g[ef]-np.interp(.5,x,g),atol=1.e-7)
    same(col(gp,'SG9_signed_kBT_nm'),sg,atol=1.e-7)
    punct=records(SRC/'F3_paired_secants.csv')
    for w in punct:
        x1,x2=[float(w[k]) for k in ['lo_nm','hi_nm']]
        e=abs(pts[x2]-pts[x1])/(x2-x1)/RT
        same([e.mean(),e.std(ddof=1)],[float(w[k]) for k in ['boot_abs_mean_kBT_nm','boot_abs_sd_kBT_nm']],atol=1.e-7)
    verified['intervals_checked']=len(punct)
    verified['historical_source_checks']='completed from delivered summaries, not raw dynamics'

if __name__=='__main__':
    if not __debug__: raise SystemExit("Use normal Python, without -O.")
    verified['versions']=[platform.python_version(),np.__version__,scipy.__version__]
    verified['assumptions']='Synthetic rates, G=10 nM, 0 to 20 pN per receptor. Baseline equilibrium at zero force, before the reporter. No new MD or experimental records.'
    w,p=checks()
    bridge_checks()
    if not (INP/'manifest.csv').is_file() and (PATH/'snapshot').is_dir() and PROJECT==PATH.parent:
        PROJECT=PATH/'snapshot'
        CP=PROJECT/'Communications_Physics_20261215'; SRC=CP/'source_data'; INP=CP/'analysis'/'inputs'
    if (INP/'manifest.csv').is_file() and (PROJECT/'data/piecewise_bell_figure3/selected_metrics.csv').is_file():
        sources()
    else:verified["historical_source_checks"]="skipped, run with --project to inspect the manuscript archive"
    (OUT/'checks.json').write_text(json.dumps(verified,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')
    print('Completed:',verified['numerical_checks'],verified['historical_source_checks'])
    print('maximum absolute errors',verified['hold_max_abs_error_nM'],verified['full_area_max_abs_error_nM_s'])
