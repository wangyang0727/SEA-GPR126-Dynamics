"""Force window, time window and two-branch controls. All curves are model predictions."""
from art import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
from matplotlib import patheffects as pathfx
from matplotlib.ticker import FixedLocator
from matplotlib.colors import Normalize
from kinetics import m,n
cols=[blue,teal,red]
nav='#1E3D63'
def families(key):
    d=tbl('F5_F6_curves')
    return list(d[d.family==key].groupby('level',sort=False))
def refline(a,coord,value):
    (a.axhline if coord=='y' else a.axvline)(value,color=gray,lw=.65,ls=(0,(2,2)),zorder=0)
def winaxis(a):
    axislog(a)
    style(a,'Receptor force (pN)','Hold time (s)',[.1,1,10,100,300],[0,5,10,15,20],(0,20),(.1,300))
def window(a,level=1.,key='speed',cm=thermal,col=navy,glow=True):
    d=tbl('F1_F6_windows')
    q=d[(d.family==key)&(d.level==level)].pivot(index='hold_s',columns='f_pN',values='delta_c_nM')
    im=a.pcolormesh(q.columns,q.index,q,cmap=cm,vmin=0,vmax=10,shading='nearest',rasterized=True)
    # At a fixed duration interpolate in force across tabulated responses.
    t=q.index.to_numpy();x=q.columns.to_numpy()
    def isoline(target):
        return np.asarray([np.interp(target,row,x,left=np.nan,right=np.nan) for row in q.to_numpy()])
    for target,w,co in [(.5,.65,'#817865'),(2.,.7,'#715842'),(1.,1.28,col)]:
        if target!=1 and key=='eps':continue
        g,=a.plot(isoline(target),t,color=co,lw=w,ls='-',solid_capstyle='round')
        if glow and target==1:g.set_path_effects([pathfx.Stroke(linewidth=2.7,foreground='#FFFCF3'),pathfx.Normal()])
    winaxis(a)
    return im
def fig1():
    """The same 1 nM contour defines both kinds of threshold."""
    f=canvas(137)
    panel(f,0,3,'a','Force sensing by a reversible SEA transition')
    a=ax(f,.5,7,173,33)
    a.axis('off');a.set(xlim=(0,173),ylim=(0,33))
    def lab(x,y,s,co=ink,sz=7.05,bold=False):
        a.text(x,y,s,color=co,ha='center',va='center',fontsize=sz,
               fontweight='bold' if bold else 'normal',zorder=10)
    def arr(p,q,co=navy,dash=False):
        a.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=8,lw=1,color=co,
                    linestyle=(0,(2.4,1.8)) if dash else '-',shrinkA=0,shrinkB=0))
    # The input schematic specifies a hold without imposing a measured waveform.
    a.fill_between([6,19],10,22,color='#E2EDFC',lw=0)
    a.plot([1,6,6,19,19,25],[10,10,22,22,10,10],color=blue,lw=1.45)
    a.plot([6,6,19,19],[8,6.6,6.6,8],c=gray,lw=.52)
    lab(13,29,'Receptor tension',ink,7.1,True);lab(3,18,r'$f$',blue,8.2);lab(12.5,3.1,r'Hold time $t$')
    arr((25,16),(31,16),blue)
    # State 0 and state 1 are cartoons. Their identifying structure is a hypothesis.
    lab(52,29,'SEA switching',ink,7.1,True)
    t=np.linspace(0,1,220)
    xx=39.2+4.45*np.sin(6*np.pi*t+.5)+.86*np.cos(2*np.pi*t)
    yy=16+4.8*np.sin(4*np.pi*t+.1)+.58*np.cos(6*np.pi*t)
    a.plot(xx,yy,color=orange,lw=1.8)
    a.plot(np.linspace(61,73,120),16+2.4*np.cos(np.linspace(.4,10.2,120))+np.linspace(-2,2,120),color=orange,lw=1.75)
    arr((46,17.6),(58.5,17.6),teal);arr((58.5,14.4),(46,14.4),teal)
    lab(52,21.6,r'$u(f)$',teal,7.3);lab(52,10.1,r'$v(f)$',teal,7.3)
    lab(39,3.1,'State 0');lab(67,3.1,'State 1')
    arr((74,16),(87.6,16),orange,True);lab(81,21,'Coupling',ink,6.35)
    lab(101.2,29,'GPR126',ink,7.1,True)
    a.fill_between([88,114],12.2,20.1,color='#E9F2F6',lw=0)
    for y in [12.2,20.1]:
        a.plot([88,114],[y,y],c='#98B6C4',lw=.52)
        for z in np.arange(88,114.6,1.55):
            a.add_patch(Circle((z,y),.59,fc='#A4BECB',ec='none'))
            a.plot([z-.2,z+.25],[y,y+(3 if y<16 else -3)],lw=.35,c='#BACFDD')
    for j in range(7):
        k=91.65+j*3.1
        a.add_patch(FancyBboxPatch((k-1.07,9.85),2.14,12.6,boxstyle='round,pad=.08,rounding_size=1.03',
                                  edgecolor='#136A70',lw=.63,facecolor=('#76C8BF' if j%2 else '#42AA9F'),zorder=4))
        if j<6:
            angle=np.linspace(0,np.pi,32)
            a.plot(k+1.55+1.55*np.cos(angle),(9.9 if j%2==0 else 22.3)+(-1 if j%2==0 else 1)*1.75*np.sin(angle),c='#136A70',lw=.84)
    lab(101,3.1,'Activation')
    arr((114,16),(120.8,16));lab(129.2,16,r'G$_s$ / AC',navy,7.9,True)
    lab(129,3.1,'Synthesis');lab(148,29,'cAMP turnover',ink,7.1,True)
    arr((137.8,16),(143.5,16));lab(150.5,16,'cAMP',teal,7.9,True)
    lab(161,20.2,'PDE',gray,6.7);arr((157,16),(164.2,16));lab(169,16,'AMP',ink,6.8)
    lab(159,3.1,'Clearance')
    f.add_artist(Line2D([.003,.996],[1-41.7/137]*2,transform=f.transFigure,c=light,lw=.5))
    panel(f,0,47,'b','Excess cAMP at the end of a hold')
    a=ax(f,13,54,82,59.7);im=window(a)
    g=tbl('F1_F5_F6_thresholds')
    z=g[(g.family=='speed')&(g.setting==1)]
    mesh=tbl('F1_F6_windows').query("family=='speed' & level==1").pivot(index='hold_s',columns='f_pN',values='delta_c_nM')
    for target,tx,ty in [(.5,1.05,187),(1,1.05,84),(2,1.05,43)]:
        row=mesh.iloc[np.argmin(abs(mesh.index-ty))];xx=np.interp(target,row.to_numpy(),mesh.columns)
        tag(a,(tx,ty),(xx,row.name),f'{target:g} nM',navy if target==1 else gray,bold=target==1)
    y0=float(z.c_10pN_30s_nM.iloc[0])
    a.plot([0,10,10],[30,30,.1],color='#5A6471',lw=.65,ls=(0,(2.2,2.1)))
    a.scatter([10],[30],marker='o',ec='white',fc=navy,s=21,lw=.7,zorder=7)
    a.annotate('10 pN, 30 s\n'+f'{y0:.4f} nM',xy=(10,30),xytext=(14.9,97),color='white',ha='center',va='center',
               weight='bold',fontsize=6.85,arrowprops=dict(arrowstyle='-',color='white',shrinkB=3,lw=.7))
    colorbar(f,im,26.2,128,68.8,2.3,'',[0,2,4,6,8,10])
    txt(f,23.6,129.1,r'$\Delta c$ (nM)',ha='right',fontsize=7.0)
    panel(f,100.7,47,'c','Steady force for a 1 nM increase')
    panel(f,100.7,92.5,'d','Waiting time at 10 pN')
    settings=[('ratio','force_inf_pN','Receptor force (pN)',(6.16,8.78),[6.5,7,7.5,8,8.5],r'Slope factor $\eta$'),
              ('speed','time_at10_s','Time to 1 nM (s)',(7.64,21.35),[10,12,14,16,18,20],r'Rate factor $\lambda$')]
    for j,(key,metric,xlab,xlim,xt,left) in enumerate(settings):
        a=ax(f,117.8,54.1+j*45.5,53.2,25.2)
        v=g[(g.family==key)&(g.target_nM==1.)]
        mid=v[metric].iloc[1]
        guide(a,'x',mid)
        a.axhspan(.61,1.39,color='#EDF6F4',lw=0,zorder=0)
        for i,(_,row) in enumerate(v.iterrows()):
            q=row[metric]
            a.plot([mid,q],[2-i]*2,color=cols[i],lw=1.36)
            point(a,q,2-i,i,5.4)
            dx=(-1 if i==2 else 1)*.043*(xlim[1]-xlim[0])
            a.text(q+dx,2-i,f'{q:.2f}',size=7.0,va='center',ha='right' if i==2 else 'left',weight='bold')
        style(a,xlab,left,[0,1,2],xt,xlim,(-.56,2.56))
        a.set_yticklabels([f'{s:g}×' for s in v.setting.to_numpy()[::-1]])
        a.tick_params(axis='y',length=0)
    save(f,'Fig1_window')

def fig5():
    f=canvas(158)
    ss=tbl('F5_kinetic_slices')
    cross=tbl('F1_F5_F6_thresholds')
    curves=tbl('F5_F6_time_contours')
    for j,key in enumerate(['ratio','speed']):
        left=88.5*j
        heads=[['Equilibrium bias at fixed rate sum','Rate scaling at fixed equilibrium'],
               ['Steady threshold','Approach to a shared plateau at 10 pN'],
               ['Force for a 30 s hold','Wait at 10 pN']]
        for row,name in enumerate(heads):
            panel(f,left,[3,54,104][row],'abcdef'[2*row+j],name[j])
        a=ax(f,left+12.3,9.5,70.5,32.5)
        b=ax(f,left+12.3,60.5,70.5,32)
        d=ax(f,left+12.3,110.5,70.5,36.2)
        axislog(d)
        style(a,'Receptor force (pN)',r'Occupancy $p_{\rm eq}$' if not j else r'Relaxation time $\tau$ (s)',
              [0,.25,.5,.75,1] if not j else [0,5,10,15,20],[0,5,10,15,20],(0,20),(-.025,1.04) if not j else (-.35,23.8))
        if not j:
            style(b,'Receptor force (pN)',r'Steady $\Delta c$ (nM)',[0,2,4,6,8,10],[0,5,10,15,20],(0,20),(-.32,10.4))
            zc=inset(b,[.115,.57,.29,.39])
            zc.set(xlim=(6.35,8.68),ylim=(.5,1.49),xticks=[6.5,7.5,8.5],yticks=[.5,1])
            guide(zc,'y',1)
            b.text(16.7,1.35,'1 nM',color=gray,size=6.5)
        else:
            style(b,'Hold time (s)',r'$\Delta c$ (nM)',[0,1,2,3],[0,15,30,45,60,75],(0,75),(-.09,3.72))
            plateau=cross[(cross.family=='speed')&(cross.target_nM==1.)].c_10pN_inf_nM.iloc[0]
            guide(b,'y',plateau)
            b.text(72,plateau+.16,f'{plateau:.3f} nM',ha='right',size=6.5)
            b.text(64,1.15,'1 nM',color=gray,size=6.5)
        guide(b,'y',1);guide(a,'x',10)
        style(d,'Receptor force (pN)','Time to 1 nM (s)',[5,10,30,100,300],[6,8,10,12,14,16,18,20],(6,20),(3.6,310))
        if not j:
            guide(d,'y',30);d.text(18.1,35.7,'30 s',size=6.5,color=gray)
        else:
            guide(d,'x',10);d.text(10.27,168,'10 pN',size=6.5,color=gray)
        for i,(level,z) in enumerate(families(key)):
            col=cols[i]
            a.plot(z.f_pN,z.p_eq if j==0 else z.tau_s,lw=1.26,c=col)
            at=z[z.f_pN==10].iloc[0]
            point(a,10,at.p_eq if j==0 else at.tau_s,i,4.35)
            if j==0:
                # The small view magnifies the same steady threshold crossings.
                for obj in (b,zc):obj.plot(z.f_pN,z.c_inf_nM,lw=1.21 if obj==b else .9,c=col)
                tx=[15.6,13.0,4.5][i];ty=[.39,.13,.62][i]
                fx=[12.8,10.7,8.55][i]
                tag(a,(tx,ty),(fx,np.interp(fx,z.f_pN,z.p_eq)),r'$\eta=$'+f'{level:g}',col)
            else:
                u=ss[(ss.family==key)&(ss.level==level)]
                b.plot(u.hold_s,u.delta_c_nM,c=col,lw=1.24)
                sx=[12.35,9.55,10.65][i]
                tag(a,[(14.5,21),(6.1,11.6),(10.8,2.3)][i],
                    (sx,np.interp(sx,z.f_pN,z.tau_s)),r'$\lambda=$'+f'{level:g}',col,back=True)
            wt=curves[(curves.family==key)&(curves.level==level)]
            d.plot(wt.force_pN,wt.hold_s,color=col,lw=1.27)
            line=cross[(cross.family==key)&(cross.setting==level)&(cross.target_nM==1.)].iloc[0]
            point(b,line.force_inf_pN if j==0 else line.time_at10_s,1,i,4.25)
            if not j:point(zc,line.force_inf_pN,1,i,3.45)
            point(d,line.force_30s_pN if j==0 else 10,30 if j==0 else line.time_at10_s,i,4.8)
            # Values and symbols are keyed to the crossing locations on the retained full curves.
            dx=15.25;dy=[213,125,73][i]
            point(d,dx,dy,i,4.25)
            d.text(dx+.44,dy,f'{level:g}×',fontsize=6.5,va='center')
            val=f'{line.force_30s_pN:.2f} pN' if not j else f'{line.time_at10_s:.2f} s'
            d.text(19.5,dy,val,fontsize=6.6,ha='right',weight='bold',va='center')
    save(f,'Fig5_rate_design')

def fig6():
    f=canvas(160)
    contours=tbl('F5_F6_time_contours')
    param=tbl('F1_F5_F6_thresholds').query("family=='eps' & target_nM==1")
    for k,(x,label) in enumerate([(0,'Steeper below 10 pN'),(58.5,'Single Bell slope'),(117,'Steeper above 10 pN')]):
        panel(f,x,3,'abc'[k],label)
        panel(f,x,49,'def'[k],['Earlier response','Reference response','Later response'][k])
        level,z=families('eps')[k]
        a=ax(f,x+12.7,9.5,42.85,29.1)
        a.set_yscale('log');guide(a,'x',10.)
        a.plot(z.f_pN,z.ku_per_s,color=cols[k],lw=1.36)
        a.plot(z.f_pN,z.kr_per_s,color=gray,lw=1.02)
        point(a,10,z.loc[z.f_pN==10,'ku_per_s'],k,4.85)
        style(a,'Force (pN)',r'Rate (s$^{-1}$)',[.001,.01,.1,1],[0,5,10,15,20],(0,20),(.0006,2.2))
        a.yaxis.set_minor_locator(mpl.ticker.NullLocator())
        a.text(.86,.72,r'$v$',color=gray,fontsize=7.5)
        a.text(15.2,1.08,r'$u$',color=cols[k],fontsize=7.5)
        a.text(4.7,1.18,r'$\epsilon=$'+['+0.6','0','−0.6'][k],fontsize=6.55,va='center')
        b=ax(f,x+12.7,55.8,42.85,35.6)
        im=window(b,level,'eps',thermal,cols[k])
        b.set_xlabel('Force (pN)')
        b.plot([0,10,10],[30,30,.1],c='#6F7985',lw=.52,ls=(0,(2,2.3)))
        point(b,10,30,k,4.75)
        val=z.loc[z.f_pN==10,'c30_nM'].iloc[0]
        # A white underlay separates the guide and the coloured contour from the callout.
        b.text(.061,.23,'10 pN, 30 s',fontsize=6.4,transform=b.transAxes,
               bbox=dict(fc='#FFFDF5',ec='none',pad=.5))
        b.text(.061,.085,f'{val:.4f} nM',color=ink,weight='bold',fontsize=7.05,transform=b.transAxes)
    colorbar(f,im,47,103,91.7,2.05,'',[0,2,4,6,8,10])
    txt(f,43.1,104,r'$\Delta c$ (nM)',ha='right',size=7.1)
    panel(f,0,114,'g','cAMP after 30 s')
    panel(f,87,114,'h','Time to reach 1 nM')
    a=ax(f,12.7,120.5,70,28.6);b=ax(f,100.5,120.5,71.1,28.6)
    guide(a,'x',10);guide(a,'y',1);guide(b,'y',30);guide(b,'x',10)
    style(a,'Force (pN)',r'$\Delta c$ (nM)',[0,2,4,6,8,10],[0,5,10,15,20],(0,20),(-.27,10.4))
    axislog(b);style(b,'Force (pN)','Hold time (s)',[5,10,30,100,300],[4,8,12,16,20],(4,20),(3.6,310))
    for i,(level,z) in enumerate(families('eps')):
        a.plot(z.f_pN,z.c30_nM,color=cols[i],lw=1.28)
        point(a,10,z.loc[z.f_pN==10,'c30_nM'],i)
        q=contours[(contours.family=='eps')&(contours.level==level)]
        b.plot(q.force_pN,q.hold_s,color=cols[i],lw=1.26)
        at=param.loc[param.setting==level,'force_30s_pN'].iloc[0]
        point(b,at,30,i)
        p=[(1.2,8.65),(1.2,7.05),(1.2,5.45)][i]
        point(a,p[0],p[1],i,4.2)
        a.text(p[0]+.72,p[1],['Steeper below','Single slope','Steeper above'][i],va='center',size=6.4)
        tag(b,[(4.39,12.6),(8.3,93),(12.75,111)][i],(at,30),f'{at:.3f} pN',cols[i],size=6.25,back=True)
    b.text(17.1,37,'30 s',color=gray,fontsize=6.55)
    a.text(17.5,1.5,'1 nM',color=gray,fontsize=6.55)
    save(f,'Fig6_piecewise')

def s8():
    f=canvas(209)
    for i,title in enumerate(['Equal-shape state distributions','Exact equilibrium control','Half-occupancy slope relative to the bound',
                              'Best common label across forces','Upper limit after 30 s at 10 pN','Finite and steady limits at fixed baseline']):
        panel(f,88*(i%2),3+52*(i//2),'abcdef'[i],title)
    v=tbl('joint_14_translated_states')
    a=ax(f,12,10,70.5,31.6)
    for k,co in enumerate([blue,red]):
        a.vlines(v['X'+str(k)+'_nm'],0,v.conditional_mass,color=co,lw=1.2)
        a.scatter(v['X'+str(k)+'_nm'],v.conditional_mass,color=co,s=18,ec='white',lw=.4,zorder=3)
    a.text(1.6,.445,'State 0',color=blue,ha='center',size=7)
    a.text(3.85,.445,'State 1',color=red,ha='center',size=7)
    style(a,'Extension (nm)','Conditional mass',[0,.2,.4],[0,1,2,3,4],(0,4.4),(0,.525))
    a=ax(f,100.5,10,70.5,31.6)
    r=tbl('joint_14_translated_curve')
    a.plot(r.force_pN,r.rate_ratio_target,color=blue,label='Bell ratio')
    a.plot(r.force_pN,r.occupancy,ls='none',marker='o',mfc='white',mec=red,ms=3.7,mew=.9,markevery=28,label='Translated states')
    style(a,'Force (pN)','Occupancy',[0,.5,1],[0,5,10,15,20],(0,20),(-.04,1.04));legend(a,'upper left')
    a=ax(f,17.2,61,65.3,32.3)
    def changes(ax,key,field,label,xlim,ticks):
        d=tbl(key);x=d[field].to_numpy()
        ind=[0,2,3,4,5,6,7,8,9]
        y=np.arange(9)[::-1]
        names=['Reference','Grid ×64','Low 0.4','Low 0.6','High 9','Sin +5','Sin −5','Tilt +1','Tilt −1']
        ax.axhspan(7.5,8.5,fc='#EDF3FB',ec='none',zorder=0)
        for h in [6.5,3.5,1.5]:ax.axhline(h,color=light,lw=.42,zorder=0)
        ax.axvline(x[0],color=gray,lw=.7,ls=(0,(2,2)),zorder=0)
        ax.hlines(y,x[0],x[ind],lw=1.05,colors=teal)
        ax.text(xlim[1]-.025*(xlim[1]-xlim[0]),8,(f'{x[0]:.2f}×' if field=='slope_over_matched' else f'{x[0]:.4f} nM'),ha='right',va='center',size=6.25,weight='bold')
        for j,i in enumerate(ind):
            ax.scatter(x[i],y[j],color=blue if i==0 else teal,marker='D' if i==0 else 'o',s=15,lw=.35,ec='white',zorder=3)
        style(ax,label,'',y,ticks,xlim,(-.6,8.6))
        ax.set_yticks(y,names,fontsize=6.15)
        ax.tick_params(axis='y',length=0,pad=2)
    changes(a,'joint_03_profile_sensitivity','slope_over_matched','Candidate slope / bound',(5.55,6.85),[5.6,6,6.4,6.8])
    a=ax(f,100.5,61,70.5,32.3);d=tbl('joint_04_grid_projection')
    a.plot(d.force_pN,d.Bell,color=blue,label='Candidate')
    a.plot(d.force_pN,d.minimax,color=teal,label='Minimax fit')
    for x in [5.75,17.4]:
        z=d.iloc[(d.force_pN-x).abs().argmin()]
        a.plot([x,x],[z.minimax,z.Bell],c=red,ls=(0,(2,2)),lw=1.)
    gap=(d.minimax-d.Bell).abs().max()
    a.text(13.75,.302,f'Max. error {gap:.3f}',ha='center',size=6.65,color=ink)
    style(a,'Common force (pN)','Occupancy',[0,.5,1],[0,5,10,15,20],(0,20),(-.04,1.04));legend(a,'upper left',fontsize=6.75)
    d=tbl('joint_10_fixed_baseline_window')
    a=ax(f,17.2,113,65.3,31.5);b=ax(f,100.5,113,70.5,31.5)
    changes(a,'joint_11_fixed_baseline_sensitivity','bound_10pN_30s_nM','Fixed-baseline limit (nM)',(.0398,.051),[.04,.043,.046,.049])
    for k,col,name in [('equilibrium_increment_bound_nM',violet,'Steady state'),('bound_endpoint_30s_nM',teal,'30 s')]:
        b.plot(d.force_pN,d[k],color=col,lw=1.5,label=name)
    style(b,'Common force (pN)',r'Fixed-baseline limit (nM)',[0,.05,.1,.15,.2],[0,5,10,15,20],(0,20),(-.005,.24))
    legend(b,'upper left',fontsize=6.7)
    b.scatter([10],[d[d.force_pN==10].bound_endpoint_30s_nM.iloc[0]],s=20,c=teal,ec='white',lw=.45,zorder=3)
    tag(b,(12.35,.024),(10,float(d[d.force_pN==10].bound_endpoint_30s_nM.iloc[0])),'0.0454 nM',teal,size=6.45)
    for field,col,marker in [('bound_endpoint_30s_nM',teal,'s'),('equilibrium_increment_bound_nM',violet,'D')]:
        b.scatter(20,d[field].iloc[-1],color=col,marker=marker,s=13,lw=.4,ec='white',clip_on=False,zorder=4)
    tag(b,(11.45,.209),(20.,d.equilibrium_increment_bound_nM.iloc[-1]),f'{d.equilibrium_increment_bound_nM.iloc[-1]:.3f} nM',violet,size=6.35)
    panel(f,0,159,'g','Smooth equilibrium crossover')
    panel(f,88,159,'h','Response at 10 pN')
    a=ax(f,12,166,70.5,32.25);b=ax(f,100.5,166,70.5,32.25)
    w=tbl('S8_smooth_force');vv=tbl('S8_smooth_time')
    for j,s in enumerate([1,0,-1]):
        col=cols[j]
        y=w[w.sign==s]; z=vv[vv.sign==s]
        a.plot(y.force_pN,y.d_log_u_per_pN,c=col,lw=1.45,label=['Steeper below','Bell','Steeper above'][j])
        if s:
            b.plot(z.hold_s,z.piecewise_nM,c=col,lw=.98,ls=(0,(3,2)),alpha=.85)
        b.plot(z.hold_s,z.smooth_nM,c=col,lw=1.45)
        root=tbl('S8_smooth_thresholds').set_index('sign').loc[s,'time_1nM_s']
        b.plot(root,1,marker=sty[j],color=col,ms=4,mec='white',mew=.5)
    style(a,'Force (pN)',r'Local slope (pN$^{-1}$)',[.1,.2,.3,.4,.5,.6],[0,5,10,15,20],(0,20),(.08,.71))
    legend(a,'upper center',ncol=3,fontsize=6.5)
    refline(b,'y',1)
    style(b,'Hold time (s)',r'$\Delta c$ (nM)',[0,1,2,4,6,8],[0,20,40,60,80,100],(0,105),(-.23,9.85))
    b.legend(handles=[Line2D([],[],lw=1.4,color=ink,label='Smooth'),Line2D([],[],lw=1.1,ls=(0,(3,2)),color=ink,label='Piecewise')],loc='upper center',ncol=2,fontsize=6.65)
    tag(b,(80,2.15),(root,1),f'{root:.1f} s',red,size=6.45)
    save(f,'FigS8_compatibility')
def s9():
    f=canvas(111)
    for i,title in enumerate(['Ratios in the admissible range','Time estimates within 20% of the input',
                              'One or two relaxation times','Effect of readout saturation']):
        panel(f,88*(i%2),3+55*(i//2),'abcd'[i],title)
    z=tbl('joint_09_noise')
    for j,key in enumerate(['valid_fraction','joint_valid_within_20pct']):
        a=ax(f,12.5+88*j,12.7,70.7,32.9)
        guide(a,'x',15)
        for i,sd in enumerate([.5,1.,2.]):
            d=z[z.sigma_area_nM_s==sd]
            a.plot(d.t_s,100*d[key],lw=1.2,color=cols[i],marker=sty[i],ms=3.8,mec='white',mew=.4)
        style(a,'Shorter probe duration (s)','Valid ratios (%)' if not j else 'Successful estimates (%)',[0,25,50,75,100],[0,5,10,15,20,25,30],(0,31),(-3,108))
        selected=z[(z.t_s==15)&(z.sigma_area_nM_s==1)].iloc[0]
        pt=(16.85,74.5) if not j else (18.25,74)
        point(a,15,100*selected[key],1,5.5)
        tag(a,pt,(15,100*selected[key]),format(selected[key],'.2%'),teal,bold=True,size=6.5)
    f.legend(handles=[linekey(cols[i],r'$\sigma_A$ = '+str(v)+' nM s') for i,v in enumerate([.5,1,2])],ncol=3,loc='center',bbox_to_anchor=(.5,1-8.45/111),fontsize=6.85)
    a=ax(f,12.5,65.4,70.7,33.5)
    d=tbl('joint_08_extra_probe')
    for i,typ in enumerate(['single','two_equal']):
        g=d[d.model==typ]
        a.plot(g.t_s,g.tau_fit_s,c=[blue,red][i],lw=1.25,marker=['o','^'][i],mec='white',ms=4,mew=.35,
            label=['Single relaxation','3 s and 30 s'][i])
    style(a,'Shorter probe duration (s)',r'Apparent $\tau$ (s)',[0,5,10,15],[0,5,10,15,20],(0,21),(0,15))
    legend(a,'upper left',ncol=2,fontsize=6.5)
    b=ax(f,100.5,65.4,70.7,33.5);d=tbl('joint_13_saturating_readout')
    for j,typ in enumerate(['Bell','constant']):
        u=d[d.model==typ].set_index('Ksat_nM')
        y=u.loc[['3','10','30','linear']].apparent_tau_s.values
        b.plot(np.arange(4),y,lw=1.3,color=cols[j],marker=sty[j],mec='white',mew=.4,ms=4.4,label=['Bell','Constant'][j])
    style(b,r'Saturation scale (nM)',r'Apparent $\tau$ (s)',[0,3,6,9,12],None,(-.28,3.25),(0,13.8))
    caxis(b,['3','10','30','Linear'])
    b.axvspan(2.52,3.24,fc='#F1F5F8',ec='none',zorder=0)
    b.text(3.125,4.5,'Constant',ha='right',va='center',size=6.35,color=teal)
    b.text(3.125,3.15,'Undefined',ha='right',va='center',size=6.4,color=ink)
    legend(b,'upper left',ncol=2,fontsize=6.55)
    save(f,'FigS9_stress')
if __name__=='__main__':
    fig1();fig5();fig6();s8();s9()
