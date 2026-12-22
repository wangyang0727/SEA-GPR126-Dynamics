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
    f=canvas(140)
    panel(f,0,3,'a','Force transmission in the model')
    a=ax(f,1,9,171,31);a.axis('off');a.set_xlim(0,171);a.set_ylim(0,31)
    def lab(x,y,s,co=ink,sz=7.35,bold=False):
        a.text(x,y,s,color=co,ha='center',va='center',fontsize=sz,fontweight='bold' if bold else 'normal')
    def arrow(x1,x2,y,co=ink,ls='-',st='-|>'):
        a.add_patch(FancyArrowPatch((x1,y),(x2,y),arrowstyle=st,mutation_scale=8,lw=1,color=co,linestyle=ls,shrinkA=0,shrinkB=0))
    a.plot([1,5,5,17,17,21],[11,11,22,22,11,11],lw=1.6,c=blue)
    a.plot([1,22],[8,8],color=gray,lw=.65)
    lab(11,27,'Tension',blue,7.6,True);lab(11,3,r'$f$ for time $t$')
    arrow(23,30,16,blue)
    # State icons are schematic. A distinct dashed arrow identifies hypothetical coupling.
    lab(51,27,'SEA conformations',navy,7.6,True)
    th=np.linspace(0,2*np.pi,150)
    a.plot(37+4.5*np.sin(3*th),16+4.8*np.sin(2*th),color=orange,lw=1.95)
    a.plot(60+np.linspace(0,10,160),16+3*np.sin(np.linspace(-1,8,160)),color=orange,lw=1.85)
    arrow(44,57,17.3,teal);arrow(57,44,14.2,teal)
    lab(50.5,21.6,r'$u(f)$',teal);lab(50.5,9.8,r'$v(f)$',teal)
    lab(37,3,'State 0');lab(65,3,'State 1')
    arrow(72,85,16,orange,(0,(2.5,1.85)))
    lab(78.5,21,'Coupling',orange,6.55)
    lab(99,27,'GPR126',navy,7.7,True)
    for y in [11.8,20.2]:
        a.plot([86,111],[y,y],c='#A1C7D0',lw=1)
        for z in np.arange(86,112,1.48):a.add_patch(Circle((z,y),.61,fc='#94BFC5',ec='none'))
    for j in range(7):
        x=89.35+j*3.12
        a.add_patch(FancyBboxPatch((x-1.09,9.7),2.18,12.6,boxstyle='round,pad=.08,rounding_size=1.05',
                                  edgecolor=teal,lw=.62,facecolor='#6BBDB2',zorder=4))
        if j<6:
            ang=np.linspace(0,np.pi,32); yy=9.9 if j%2==0 else 22.1
            a.plot(x+1.56+1.56*np.cos(ang),yy+(-1 if j%2==0 else 1)*1.8*np.sin(ang),c=teal,lw=.85)
    lab(99,3,'Effective activation')
    arrow(112.5,118.3,16,nav)
    lab(128,16,r'G$_s$ / AC',nav,8.6,True);lab(128,3,'Production')
    arrow(136,143,16,nav)
    lab(157,27,'Excess cAMP',nav,7.6,True)
    tt=np.linspace(0,1,121); yy=8.6*(1-np.exp(-9*tt))**3*np.exp(-4.1*np.maximum(tt-.5,0))
    a.fill_between(145+23*tt,11,11+yy,color='#CEE4F5',lw=0)
    a.plot(145+23*tt,11+yy,color=blue,lw=1.45)
    lab(156.5,3,'PDE clearance')
    f.add_artist(Line2D([0,1],[1-42/140]*2,transform=f.transFigure,c=light,lw=.6))
    panel(f,0,48,'b','Force and duration at the end of a hold')
    a=ax(f,13.5,57.5,67.3,55.5)
    im=window(a)
    a.plot([0,10,10],[30,30,.1],color='#475366',lw=.77,ls=(0,(2,2)))
    a.scatter([10],[30],marker='o',ec='white',fc=navy,s=18,lw=.6,zorder=5)
    a.annotate('10 pN, 30 s',xy=(10.,30),xytext=(13.8,84),color='white',ha='center',fontsize=7,
               arrowprops=dict(arrowstyle='-',color='white',shrinkB=3,lw=.7))
    a.text(.8,135,'1 nM',fontsize=7,weight='bold',color=navy)
    a.annotate('',xy=(7.4,112),xytext=(3.4,141),arrowprops=dict(arrowstyle='-',lw=.7,color=navy))
    colorbar(f,im,25.5,128.8,53,2.2,'',[0,2,4,6,8,10])
    txt(f,22.5,129.6,r'$\Delta c$ (nM)',ha='right',fontsize=7.15)
    panel(f,91,48,'c','Moving the steady force threshold')
    panel(f,91,94.6,'d','Changing the time to 1 nM')
    df=tbl('F1_F5_F6_thresholds')
    for j,(key,metric,xlab,xlim,xt,left) in enumerate([
        ('ratio','force_inf_pN','Steady threshold (pN)',(5.9,8.94),[6,7,8],r'Slope factor'),
        ('speed','time_at10_s','Wait at 10 pN (s)',(8,21.5),[10,15,20],r'Rate factor')]):
        a=ax(f,112,54.5+j*46.2,59.3,24.8)
        g=df[(df.family==key)&(df.target_nM==1.)]
        for i,(_,v) in enumerate(g.iterrows()):
            q=v[metric]
            a.plot([xlim[0],q],[2-i]*2,color=cols[i],lw=1.05,alpha=.6)
            a.scatter(q,2-i,s=28,marker=sty[i],c=cols[i],edgecolor='white',lw=.4,zorder=3)
            a.text(q+.045*(xlim[1]-xlim[0]),2-i,f'{q:.2f}',size=7.1,va='center',color=cols[i],weight='bold')
        style(a,xlab,left,[0,1,2],xt,xlim,(-.53,2.55))
        a.set_yticklabels([f'{z:g}×' for z in g.setting.to_numpy()[::-1]])
        a.tick_params(axis='y',length=0)
    save(f,'Fig1_window')

def fig5():
    f=canvas(159)
    ss=tbl('F5_kinetic_slices')
    for j,key in enumerate(['ratio','speed']):
        left=j*87
        for row,name in enumerate([['Change the equilibrium bias','Scale both rates together'],
                              ['Steady cAMP increment','Approach to the plateau at 10 pN'],
                              ['Shift the required force','Shift the required duration']]):
            panel(f,left,3+row*52.8,'abcdef'[2*row+j],name[j])
        a=ax(f,left+12.7,9.5,70.2,34);b=ax(f,left+12.7,62.1,70.2,33.5)
        d=ax(f,left+12.7,115.1,70.2,32.2)
        for i,(level,z) in enumerate(families(key)):
            tag=('%g×'%level)
            col=cols[i]
            a.plot(z.f_pN,z.p_eq if j==0 else z.tau_s,lw=1.44,c=col,label=tag)
            if j==0:b.plot(z.f_pN,z.c_inf_nM,lw=1.45,c=col)
            else:
                u=ss[(ss.family==key)&(ss.level==level)]
                b.plot(u.hold_s,u.delta_c_nM,c=col,lw=1.42)
            contours=tbl('F5_F6_time_contours');wt=contours[(contours.family==key)&(contours.level==level)]
            d.plot(wt.force_pN,wt.hold_s,c=col,lw=1.45)
            cross=tbl('F1_F5_F6_thresholds')
            line=cross[(cross.family==key)&(cross.setting==level)&(cross.target_nM==1.)].iloc[0]
            b.scatter(line.force_inf_pN if j==0 else line.time_at10_s,1,c=col,s=21,marker=sty[i],lw=.42,ec='white',zorder=4)
            d.scatter(line.force_30s_pN if j==0 else 10,30 if j==0 else line.time_at10_s,c=col,s=21,marker=sty[i],lw=.42,ec='white',zorder=4)
        style(a,'Receptor force (pN)',r'$p_{\rm eq}$' if not j else r'$\tau$ (s)',[0,.25,.5,.75,1] if not j else [0,5,10,15,20],[0,5,10,15,20],(0,20),(-.025,1.04) if not j else (-.35,23.8))
        legend(a,'upper left' if not j else 'upper right',fontsize=6.9,ncol=1)
        if not j:
            style(b,'Receptor force (pN)',r'$\Delta c_\infty$ (nM)',[0,2,4,6,8,10],[0,5,10,15,20],(0,20),(-.3,10.4))
            b.text(.65,2,'1 nM',color=gray,size=6.85)
        else:
            style(b,'Hold time (s)',r'$\Delta c$ (nM)',[0,1,2,3],[0,15,30,45,60,75],(0,75),(-.1,3.47))
            b.text(56,1.23,'1 nM',color=gray,size=6.85)
        refline(b,'y',1)
        axislog(d)
        style(d,'Receptor force (pN)','Time to 1 nM (s)',[5,10,30,100,300],[6,8,10,12,14,16,18,20],(6,20),(3.6,310))
        if j==0:
            refline(d,'y',30);d.text(16.,36,'30 s',size=7,color=gray)
        else:
            refline(d,'x',10);d.text(10.6,110,'10 pN',size=7,color=gray)
    save(f,'Fig5_rate_design')

def fig6():
    f=canvas(163)
    for k,(x,label) in enumerate([(0,'Steeper below 10 pN'),(58.5,'Single Bell slope'),(117,'Steeper above 10 pN')]):
        panel(f,x,3,'abc'[k],label)
        panel(f,x,52.5,'def'[k],['Early rise','Reference window','Delayed rise'][k])
        level,z=families('eps')[k]
        a=ax(f,x+13.05,9.8,41.9,30.9)
        a.set_yscale('log');refline(a,'x',10.)
        a.plot(z.f_pN,z.ku_per_s,color=cols[k],lw=1.5)
        a.plot(z.f_pN,z.kr_per_s,color=gray,lw=1.15)
        a.scatter([10],z.loc[z.f_pN==10,'ku_per_s'],marker=sty[k],s=19,c=cols[k],ec='white',lw=.4,zorder=4)
        style(a,'Force (pN)',r'Rate (s$^{-1}$)',[.001,.01,.1,1],[0,5,10,15,20],(0,20),(.0006,1.9))
        a.yaxis.set_minor_locator(mpl.ticker.NullLocator())
        a.text(1.,.98,r'$v$',color=gray,fontsize=7.65)
        a.text(16.15,.89,r'$u$',color=cols[k],fontsize=7.65)
        b=ax(f,x+13.05,59.4,41.9,35.7)
        im=window(b,level,'eps',thermal,cols[k])
        b.set_xlabel('Force (pN)')
        b.plot([10],[30],marker=sty[k],ms=4.3,c=cols[k],mec='white',mew=.68)
        # Annotate the actual 10 pN, 30 s response.
        b.text(.07,.12,f"{z.loc[z.f_pN==10,'c30_nM'].iloc[0]:.4f} nM",color=cols[k],weight='bold',fontsize=7.,transform=b.transAxes)
        if k==2:
            b.text(.067,.835,'Below 1 nM',transform=b.transAxes,color=ink,fontsize=6.4)
    colorbar(f,im,59,108,68,2.2,'',[0,2,4,6,8,10]);txt(f,55,109,r'$\Delta c$ (nM)',ha='right',size=7.2)
    panel(f,0,118,'g','Response after 30 s')
    panel(f,87,118,'h','Time to 1 nM at each force')
    a=ax(f,12,124.5,70.6,26.2);b=ax(f,100.5,124.5,70.8,26.2)
    for i,(e,z) in enumerate(families('eps')):
        a.plot(z.f_pN,z.c30_nM,color=cols[i],lw=1.5)
        a.scatter(10,z.loc[z.f_pN==10,'c30_nM'],marker=sty[i],s=18,c=cols[i],ec='white',lw=.4,zorder=4)
        data=tbl('F5_F6_time_contours')
        q=data[(data.family=='eps')&(data.level==e)]
        b.plot(q.force_pN,q.hold_s,color=cols[i],lw=1.45)
    refline(a,'x',10);refline(a,'y',1);refline(b,'y',30);refline(b,'x',10)
    style(a,'Force (pN)',r'$\Delta c$ (nM)',[0,2,4,6,8,10],[0,5,10,15,20],(0,20),(-.27,10.4))
    axislog(b);style(b,'Force (pN)','Hold time (s)',[5,10,30,100,300],[4,8,12,16,20],(4,20),(3.6,310))
    b.text(17.2,38,'30 s',color=gray,fontsize=6.8)
    save(f,'Fig6_piecewise')
def s8():
    f=canvas(209)
    for i,title in enumerate(['Equal-shape state distributions','Exact equilibrium control','Effect on the half-occupancy slope',
                              'One label across all forces','Effect on the 30 s limit at 10 pN','Fixed baseline at two durations']):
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
        names=['Base','Grid ×64','Low .4','Low .6','High 9','Sin +5','Sin −5','Tilt +1','Tilt −1']
        ax.axvline(x[0],color=gray,lw=.7,ls=(0,(2,2)),zorder=0)
        ax.hlines(y,x[0],x[ind],lw=1.,colors=teal)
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
    a.text(13.0,.31,'Error 0.333',ha='center',size=7.05,color=red)
    style(a,'Common force (pN)','Occupancy',[0,.5,1],[0,5,10,15,20],(0,20),(-.04,1.04));legend(a,'upper left',fontsize=6.75)
    d=tbl('joint_10_fixed_baseline_window')
    a=ax(f,17.2,113,65.3,31.5);b=ax(f,100.5,113,70.5,31.5)
    changes(a,'joint_11_fixed_baseline_sensitivity','bound_10pN_30s_nM','Fixed-baseline limit (nM)',(.0398,.051),[.04,.043,.046,.049])
    for k,col,name in [('equilibrium_increment_bound_nM',violet,'Steady state'),('bound_endpoint_30s_nM',teal,'30 s')]:
        b.plot(d.force_pN,d[k],color=col,lw=1.5,label=name)
    style(b,'Common force (pN)',r'Fixed-baseline limit (nM)',[0,.05,.1,.15,.2],[0,5,10,15,20],(0,20),(-.005,.24))
    legend(b,'upper left',fontsize=6.7)
    b.scatter([10],[d[d.force_pN==10].bound_endpoint_30s_nM.iloc[0]],s=20,c=teal,ec='white',lw=.45,zorder=3)
    b.text(10.5,.025,'0.045 nM',fontsize=6.8,color=teal)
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
    b.annotate('72.1 s',xy=(72.1256,1),xytext=(77,2.05),fontsize=6.7,ha='center',color=red,arrowprops=dict(arrowstyle='-',color=red,lw=.6))
    save(f,'FigS8_compatibility')
def s9():
    f=canvas(111)
    for i,title in enumerate(['Probe duration and area noise','Recovery within 20% of the input time',
                              'Two exponential components','Saturating readout']):
        panel(f,88*(i%2),3+55*(i//2),'abcd'[i],title)
    z=tbl('joint_09_noise')
    for j,key in enumerate(['valid_fraction','joint_valid_within_20pct']):
        a=ax(f,12.5+88*j,12,70.7,34)
        for i,sd in enumerate([.5,1.,2.]):
            d=z[z.sigma_area_nM_s==sd]
            a.plot(d.t_s,100*d[key],lw=1.2,color=cols[i],marker=sty[i],ms=3.8,mec='white',mew=.4)
        style(a,'Shorter probe duration (s)','Valid ratios (%)' if not j else 'Successful estimates (%)',[0,25,50,75,100],[0,5,10,15,20,25,30],(0,31),(-3,105))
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
    b.annotate('Undefined',xy=(3,.2),xytext=(3.08,3.1),ha='right',size=6.7,color=teal,arrowprops=dict(arrowstyle='->',lw=.6,color=teal))
    legend(b,'upper left',ncol=2,fontsize=6.55)
    save(f,'FigS9_stress')
if __name__=='__main__':
    fig1();fig5();fig6();s8();s9()
