from art import *

def fig2():
    d=tbl('F2_ectodomain_trace');s=tbl('F2_ca_coordinates').query('model==1')
    x=pts(s);origin=x.mean(0)
    ex=unit(x[11]-x[1]+x[95]-x[104]);ey=unit(np.cross(np.cross(ex,x[5]-x[103]),ex));ez=np.cross(ex,ey)
    V=np.c_[ex,ey,ez]
    f=canvas(168)
    panel(f,0,3,'a','SEA within the GPR126 ectodomain')
    panel(f,56,3,'b','Terminal strands and anchors')
    panel(f,121,3,'c','Arg405 contacts in 6V55')
    a=ax(f,.5,7,53,41)
    def tint(t):
        if 400<=t<=504:return teal,2.15,15
        if 504<t<=570:return violet,1.7,9
        return '#9FB4C5',.95,0
    p=trace(a,d,V,origin,tint,smooth=True)
    a.set(xlim=(-9.6,2.65),ylim=(-6.48,2.85))
    a.text(.33,1.87,'SEA',color=teal,fontsize=7.1,weight='bold')
    a.text(-5.1,2.22,'505–570',color=violet,fontsize=6.9,ha='center')
    a.text(-9.44,-6.0,'6V55  ·  Chain A',size=7.0)
    bar(a,-.5,-6,2,'2 nm',.18)
    a=ax(f,56,7,63,41)
    def tint2(t):
        if 400.5<=t<412.5:return blue,3.06,7
        if 494.5<=t<=504.1:return red,3.06,7
        if 472<=t<477:return gold,1.25,0
        if 418.5<=t<434.5 or 477.5<=t<487.5:return '#53A99E',2.6,1
        return '#B5C5D1',1.45,0
    p=trace(a,s,V,origin,tint2)
    a.set(xlim=(-3.08,2.45),ylim=(-1.92,1.68))
    for r1,r2 in [(405,503),(407,501),(409,498),(409,499),(411,496)]:
        a.plot(*np.stack([p[r1][:2],p[r2][:2]]).T,color='#455668',lw=.75,zorder=3)
    nn=np.array([p[i] for i in [400,401,402]]).mean(0)[:2];cc=np.array([p[i] for i in [502,503,504]]).mean(0)[:2]
    for xy,col,anchor,pt in [(nn,blue,'400–402',(-2.98,1.13)),(cc,red,'502–504',(-2.96,-1.35))]:
        a.scatter(*xy,s=27,c=col,zorder=7,edgecolor='white',lw=.7)
        a.annotate(anchor,xy,pt,ha='left',va='center',fontsize=6.95,color=col,weight='bold',
                   arrowprops=dict(arrowstyle='-',lw=.72,color=col,shrinkB=3),zorder=6)
    a.text(.44,1.31,'α helices',color=teal,fontsize=6.8)
    tag(a,(-2.97,.12),tuple(p[473][:2]),'Loop',gold,size=6.3,back=True)
    a.text(.34,-1.38,'Antiparallel strands',va='center',ha='center',fontsize=6.8)
    bar(a,1.37,-1.74,.75,'0.75 nm',.03)
    # Atomic view in a plane spanned by the backbone and flanking distances.
    a=ax(f,120,7,54,41)
    da=tbl('F2_contact_atoms');at={(z.residue,z.atom):np.array([z.x_nm,z.y_nm,z.z_nm]) for z in da.itertuples()}
    ca=at[405,'CA'];vx=unit(at[551,'O']-at[503,'O'])
    vz=unit(np.cross(vx,at[405,'CA']-at[503,'O']));vy=np.cross(vz,vx)
    pr={k:(x-ca)@np.c_[vx,vy,vz] for k,x in at.items()}
    bonds=[('N','CA'),('CA','C'),('C','O'),('CA','CB'),('CB','CG'),('CG','CD'),('CD','NE'),('NE','CZ'),('CZ','NH1'),('CZ','NH2')]
    color={405:blue,503:red,551:violet}
    for n in [405,503,551]:
        for v,w in bonds:
            if n!=405 and (v,w) not in bonds[:3]:continue
            p,q=pr[n,v],pr[n,w]
            a.plot([p[0],q[0]],[p[1],q[1]],color=color[n],lw=2,zorder=2)
        for (m,atom),v in pr.items():
            if m!=n or (n!=405 and atom not in ['N','CA','C','O']):continue
            a.scatter(*v[:2],s=16,c=color[n],zorder=3,edgecolor='white',lw=.45)
    for p1,p2 in [((405,'N'),(503,'O')),((405,'NH1'),(551,'O'))]:
        p,q=pr[p1],pr[p2];a.plot(*np.array([p[:2],q[:2]]).T,color=gray,lw=.9,ls=(0,(2,1.4)),zorder=1)
        for pt in (p,q):a.scatter(*pt[:2],s=25,fc='none',ec=ink,lw=.48,zorder=5)
    a.set_aspect('equal');a.axis('off')
    a.set(xlim=(-.67,1.05),ylim=(-.92,.39))
    for X,Y,S,C in [(-.42,-.73,'Asn503',red),(.75,-.72,'Tyr551',violet),(.02,.24,'Arg405',blue)]:
        a.text(X,Y,S,fontsize=7.2,weight='bold',ha='center',color=C)
    for r1,r2,X,Y in [((405,'N'),(503,'O'),-.45,.035),((405,'NH1'),(551,'O'),.53,.015)]:
        distance=np.linalg.norm(at[r1]-at[r2]);mid=(pr[r1][:2]+pr[r2][:2])/2
        tag(a,(X,Y),mid,f'{distance:.3f} nm',gray,ha='center',size=6.7,back=True)
    panel(f,0,55,'d','Doubling five link stiffnesses')
    a=ax(f,12.5,66,41.3,33.5);d=tbl('F2_perturbation').query("factor==2")
    for k,(v,g) in enumerate(d.groupby('rc_nm')):
        for z in g.itertuples():
            v1,v2=z.fractional_drop_compliance*100,z.fractional_drop_local_variance*100
            dx=(k-1)*.14+(z.model-3)*.021
            a.plot([0+dx,1+dx],[v1,v2],color=colors[k],alpha=.5,lw=.64)
            a.plot([0+dx,1+dx],[v1,v2],color=colors[k],lw=0,ms=3.3,marker=sty[k],mec='white',mew=.3)
    axislog(a)
    style(a,'','Decrease (%)',[.01,.1,1,10],None,(-.4,1.4),(.007,42))
    caxis(a,['End-to-end\ncompliance','Local distance\nvariance'])

    d=tbl('F2_pair_means')
    for i,(title,field,ylabel,yl,yt) in enumerate([('Native contacts','Q',r'Contact fraction $Q$',(.19,.68),[.2,.3,.4,.5,.6]),
                                ('β structure','fb',r'Fraction $b$',(.02,.46),[.1,.2,.3,.4])]):
        panel(f,58.5+i*58.5,55,'ef'[i],title)
        broken(f,70+i*58.5,66,43,33.5,d,field,ylabel,yl,yt)
    f.legend(handles=[dotkey(blue,'o','Folded start (A)',5),dotkey(red,'^','Low-contact start (B)',5.5),linekey('#9CAFC1','Paired centre',lw=1.)],
             loc='center',ncol=3,fontsize=6.5,bbox_to_anchor=(.663,1-60.8/168),columnspacing=1.1)
    keyrow(f,28,60.8,[dotkey(c,m,l,4.6) for c,m,l in zip(colors,sty,['1.0','1.2','1.5 nm'])],fs=6.3,spacing=1)
    cross=tbl('F2_cross_band')
    for i,(key,lab) in enumerate([('Q','Contact difference'),('fb','β difference')]):
        panel(f,58.5*i,115,'gh'[i],lab)
        a=ax(f,13+58.5*i,121.8,42.5,28)
        ar=cross[cross.metric==key].pivot(index='centre_A_nm',columns='centre_B_nm',values='long_A_minus_short_B')
        im=a.imshow(ar,origin='upper',cmap=norm,interpolation='none',aspect='auto',vmin=.07,vmax=.215)
        a.set_xticks(range(7),[f'{v:g}' for v in ar.columns],rotation=40,ha='right',rotation_mode='anchor')
        a.set_yticks(range(5),[f'{v:.2f}' for v in ar.index])
        a.tick_params(length=0,labelsize=6.15,pad=2)
        a.set_ylabel('Long A (nm)',fontsize=7)
        a.set_xlabel('Short B (nm)',fontsize=7,labelpad=.9)
        mx=np.unravel_index(np.argmin(ar.to_numpy()),ar.shape)
        for (r,c),val in np.ndenumerate(ar.values):
            tc='white' if val>.166 else '#0A1927'
            a.text(c,r,f'{val:.2f}',ha='center',va='center',fontsize=6.05,color=tc)
        from matplotlib.patches import Ellipse
        a.add_patch(Ellipse((mx[1],mx[0]),.98,.79,fc='none',ec=red,lw=.75,zorder=5))
    cc=colorbar(f,im,46,160,63,1.9,'',[.07,.10,.14,.18,.21])
    txt(f,42.6,161.1,'A − B in g and h',ha='right',fontsize=6.5)
    keyrow(f,146.5,161.2,[dotkey(navy,'o','All centres',4.9),dotkey('white','o','Omit one',4.8,edge=navy)],fs=6.2,spacing=.8)
    panel(f,117,115,'i','Best monotone calibration')
    a=ax(f,129,121.8,42,28);z=tbl('S2_deletion_bounds').query("abscissa=='mean'")
    for j,(k,c,mk) in enumerate([('Q',navy,'o'),('fb',teal,'s'),('fa',violet,'^')]):
        b=z[z.metric==k];val=b.error.iloc[0];v=b.error.values[1:]
        a.scatter(j+np.linspace(-.21,.21,len(d)),v,marker=mk,ec=c,lw=.55,facecolor='white',s=11)
        a.scatter(j,val,color=c,marker=mk,zorder=4,ec='white',lw=.4,s=26)
        a.text(j,val+.012,f'{val:.3f}',color=ink,ha='center',va='bottom',size=6.65,weight='bold')
    style(a,'',r'Minimum worst error $E_\infty$',[0,.05,.1,.15],None,(-.48,2.48),(0,.195))
    caxis(a,[r'$Q$','β','α'])
    save(f,'Fig2_structure')

def broken(f,x,y,w,h,d,k,ytitle,yl,yt):
    half=[(1.32,2.07),(4.72,5.14)]
    for j,ids in enumerate([slice(0,7),slice(7,12)]):
        a=ax(f,x+(w*.55+2)*j,y,w*.55 if not j else w*.45-2,h)
        g=d.iloc[ids]
        for row in g.itertuples():
            a.plot([row.xi_A,row.xi_B],[getattr(row,k+'_A'),getattr(row,k+'_B')],c='#A1B6C8',lw=.82,zorder=0)
        for u,col,m in [('A',blue,'o'),('B',red,'^')]:
            a.scatter(g['xi_'+u],g[k+'_'+u],color=col,marker=m,ec='white',linewidth=.4,s=19 if m=='o' else 22,zorder=3)
        style(a,'',ytitle if not j else '',yt,[1.4,1.7,2] if not j else [4.8,5.0],half[j],yl)
        if j:a.spines.left.set_visible(False);a.set_yticks([])
        for u in ([1] if not j else [0]):
            a.plot([u-.03,u+.03],[-.022,.022],transform=a.transAxes,c=ink,lw=.72,clip_on=False)
    txt(f,x+w/2,y+h+8.3,r'Mean extension $\bar{\xi}$ (nm)',ha='center',size=7.6)
def fig3():
    f=canvas(164);z=tbl('F3_profile');tb=tbl('F3_paired_secants');mm=read('04_window_table.csv')
    panel(f,0,3,'a','Free energy along the extension coordinate')
    panel(f,88,3,'b','Local gradient and interval estimates')
    panel(f,0,58,'c','Effective samples across 114 windows')
    panel(f,88,58,'d','Predicted minus observed mean extension')
    a=ax(f,13,9,69,36);band(a)
    x=z.xi_nm
    a.plot(x,z.relative_G_kJ_mol,color=dkblue,lw=1.36)
    style(a,r'Projected extension $\xi$ (nm)',r'$G(\xi)-G(0.5\,\mathrm{nm})$ (kJ mol$^{-1}$)',[0,50,100,150,200],[1,3,5,7,9],(.5,10.5),(-4,226))
    tag(a,(1.,167),(1.7,78),'1.4–2.0 nm',blue,size=6.6,back=True)
    tag(a,(3.65,202),(4.95,121),'4.8–5.1 nm',orange,size=6.6)
    a.text(6.45,25,'Paired restraints',size=6.6)
    for ii,c in enumerate([blue,orange]):a.axvspan(5.73+.28*ii,5.95+.28*ii,ymin=.12,ymax=.165,color=c,alpha=.32,lw=0)
    a=ax(f,101,9,70.5,36);band(a)
    a.plot(x,z.smooth_abs_kBT_nm,color=dkblue,lw=1.25,label='Local magnitude')
    a.errorbar(tb.mid_nm,tb.boot_abs_mean_kBT_nm,tb.boot_abs_sd_kBT_nm,fmt='o',ms=2.75,ecolor=red,color=red,elinewidth=.78,mec=red,mew=.72,capsize=2.3,
            label='Interval mean ± s.d.',zorder=3)
    style(a,r'Projected extension $\xi$ (nm)',r'Gradient ($k_{\rm B}T$ nm$^{-1}$)',[0,5,10,15,20,25],[1,3,5,7,9],(.5,10.5),(-.5,28))
    legend(a,'upper right',fontsize=6.35)
    # Show the largest interval uncertainty on its own scale. The same resamples
    # provide both the full-scale point and this magnified view.
    peak=tb.loc[tb.boot_abs_sd_kBT_nm.idxmax()]
    assert np.isclose(peak.mid_nm,1.75)
    zm=inset(a,[.257,.731,.198,.236]);zm.set(xlim=(1.48,2.02),ylim=(20.45,22.1),yticks=[20.5,22],xticks=[1.75])
    zm.errorbar(peak.mid_nm,peak.boot_abs_mean_kBT_nm,peak.boot_abs_sd_kBT_nm,fmt='o',ms=3.1,c=red,lw=.85,capsize=3,mew=.75)
    zm.set_yticklabels(['20.5','22']);zm.tick_params(axis='both',labelsize=6)
    a.annotate('',xy=(1.75,21.25),xytext=(2.62,22.33),arrowprops=dict(arrowstyle='-',shrinkB=3,lw=.55,color=red))
    a=ax(f,15.4,64.5,66.6,34.6);band(a)
    for k,(gr,q) in enumerate(mm.groupby('group')):
        a.scatter(q.centre_nm,q.N_eff,c=colors[k],marker=sty[k],s=11 if k<2 else 15,lw=.3,ec='white',zorder=3)
    axislog(a);style(a,'Restraint centre (nm)',r'Reported $N_{\rm eff}$',[10,100,1000,10000],[1,3,5,7,9,11],(.3,11.35),(7,15000))
    a.set_yticklabels(['10','100','1,000','10,000'])
    for i,(xx,x1,yy) in enumerate([(1.55,.86,19),(1.9,2.72,10),(4.95,6.55,19)]):
        y=float(mm.loc[np.isclose(mm.centre_nm,xx),'N_eff'].iloc[0])
        a.annotate(f'{int(y)}',xy=(xx,y),xytext=(x1,yy),size=6.6,ha='center',va='center',color=ink,
                 arrowprops=dict(arrowstyle='-',shrinkB=1.5,lw=.55,color=gray))

    a=ax(f,101.5,64.5,70.3,34.6);d=tbl('S4_restrained_means')
    a.axhline(0,c=gray,lw=.64)
    sel=d[d.centre_nm<=3.2]
    a.vlines(sel.centre_nm,0,sel.residual_pm,color='#85A8C8',lw=.8)
    a.scatter(sel.centre_nm,sel.residual_pm,c=blue,s=12,ec='white',lw=.31)
    a.scatter(2.,d.loc[d.centre_nm==2,'residual_pm'],c=red,s=23,ec='white',lw=.4,zorder=4)
    a.text(2.11,55,f"{d.loc[d.centre_nm==2,'residual_pm'].iloc[0]:.1f} pm",c=ink,size=7.,weight='bold')
    style(a,'Restraint centre (nm)','Residual (pm)',[-20,0,20,40,60],[1.,1.5,2.,2.5,3.],(.73,3.26),(-28,66))
    panel(f,0,112,'e','Short-extension density under a tilt')
    a=ax(f,13.6,119,68.5,33.1)
    td=tbl('joint_15_density')
    for j,(force,g) in enumerate(td.groupby('force_pN')):
        a.plot(g.xi_nm,g.density_per_nm,c=colors[j],lw=1.35,label=f'{force:g} pN')
    style(a,r'Projected extension $\xi$ (nm)',r'Density (nm$^{-1}$)',xt=[.5,1,1.5,2],xl=(.5,2.05))
    for j,(force,g) in enumerate(td.groupby('force_pN')):
        xy=float(g.xi_nm.loc[(g.xi_nm-[.61,.79,1.03][j]).abs().idxmin()])
        point(a,xy,np.interp(xy,g.xi_nm,g.density_per_nm),j,3.9)
        tag(a,[(.56,2.05),(.81,2.62),(1.04,3.05)][j],(xy,np.interp(xy,g.xi_nm,g.density_per_nm)),f'{force:g} pN',colors[j],size=6.4,back=True)
    panel(f,88,112,'f','Sensitivity to reported dispersion')
    a=ax(f,101.5,119,70.3,33.1);m=tbl('S4_moment_check')
    lv=[1.,1.1,1.2]
    count=[int(m[k].sum()) for k in ['flag','flag_sd_x110','flag_sd_x120']]
    a.vlines(range(3),0,count,color=[red,orange,blue],lw=1.9,alpha=.8)
    for j,v in enumerate(count):
        point(a,j,v,j,5.75,[red,orange,blue][j]);a.text(j,v+.77,str(v),ha='center',size=7,weight='bold')
    caxis(a,['Reported','+10%','+20%']);a.set_xlabel('Assumed increase in window s.d.')
    style(a,'','Flagged pairs (of 113)',[0,3,6,9],None,(-.6,2.6),(0,11.4))
    save(f,'Fig3_mechanics')

def fig4():
    z=tbl('F4_tilt');p=tbl('F4_midpoint_density');g=tbl('F4_spacing');r=info('landscape')['midpoint']
    f0=r['force_pN'];x=z.force_pN
    f=canvas(165)
    panel(f,0,3,'a','Full and conditional weights')
    panel(f,88,3,'b','Density at the crossover force')

    panel(f,0,57,'c','Slope limit at matched occupancy')
    panel(f,88,57,'d','A finite force span about the crossover')
    a=ax(f,13.5,10,68,36.8)
    a.axvline(f0,color=gray,ls=(0,(1.5,2)),lw=.7)
    for col,k,label in [(blue,'short','Short'),(teal,'middle','Middle'),(red,'long','Long')]:
        a.plot(x,z[k],color=col,lw=1.5)
        a.scatter(f0,r[k],s=18,c=col,ec='white',lw=.4,zorder=4)
    a.plot(x,z.conditional,color=violet,lw=1.45,ls=(0,(3,2)))
    a.scatter(f0,.5,s=16,c=violet,zorder=4,marker='D',ec='white',lw=.4)
    a.text(34.45,.86,'Short',color=blue)
    a.text(f0+.97,.112,r'$F_*$'+f' = {f0:.2f} pN',size=6.45,ha='left',bbox=dict(fc='white',ec='none',pad=.4))
    a.text(40.56,.81,'Long',color=red)
    a.text(39.23,.648,'Middle',color=teal)
    a.text(34.35,.29,'Long given\nshort or long',color=violet)
    a.annotate('',xy=(37.63,.14),xytext=(36.35,.29),arrowprops=dict(arrowstyle='-',lw=.65,color=violet))
    style(a,r'Tilt force $F$ (pN)','Probability',[0,.25,.5,.75,1],[34,36,38,40,42],(34,43),(-.018,1.04))
    a=ax(f,102,10,67.9,36.8)
    for (l,u,c,pc) in [(.5,2,blue,'short'),(2,8.5,teal,'middle'),(8.5,10.5,red,'long')]:
        part=p[(p.xi_nm>=l)&(p.xi_nm<=u)]
        a.fill_between(part.xi_nm,part.probability_density_per_nm,color=c,alpha=.22,lw=0)
        a.plot(part.xi_nm,part.probability_density_per_nm,c=c,lw=1.3)
        a.text((l+u)/2,.87,f'{r[pc]:.1%}',ha='center',color=c,size=7.1,weight='bold')
    for v in [2,8.5]:a.axvline(v,color=gray,lw=.65,ls=(0,(1.5,2)))
    a.text(5.25,.70,'Intermediate extensions',color=teal,ha='center',size=7.1)
    style(a,r'Projected extension $\xi$ (nm)',r'Density (nm$^{-1}$)',[0,.2,.4,.6,.8],[.5,2,4,6,8.5,10.5],(.5,10.5),(0,.946))
    a.set_xticklabels(['0.5','2','4','6','8.5','10.5'])
    a=ax(f,13.5,64.6,68,35.1);u=tbl('S5_occupancy_bound')
    a.fill_between(u.response,u.upper_limit_per_pN,0,color=teal,alpha=.14,lw=0)
    a.plot(u.response,u.upper_limit_per_pN,color=teal,lw=1.5)
    a.scatter(.5,r['cond_slope_per_pN'],s=20,c=violet,marker='D',lw=.45,ec='white',zorder=4)
    a.scatter(.5,r['half_response_bound_per_pN'],s=20,c=teal,marker='s',lw=.45,ec='white',zorder=4)
    a.vlines(.5,r['half_response_bound_per_pN'],r['cond_slope_per_pN'],ls=(0,(2,2)),lw=.75,color=gray)
    a.text(.54,.506,f"{r['cond_slope_per_pN']:.3f}  Conditional",size=6.75,va='center',color=violet)
    a.text(.535,.28,f"{r['half_response_bound_per_pN']:.3f}  Maximum",size=6.75,color=teal)
    tag(a,(.17,.377),(.50,.377),f"{r['cond_slope_per_pN']/r['half_response_bound_per_pN']:.2f}×",gray,size=7.3,bold=True)
    style(a,r'Mean response at $F_*$','Slope (pN$^{-1}$)',[0,.1,.2,.3,.4,.5],[0,.25,.5,.75,1],(0,1),(0,.58))
    a=ax(f,102,64.6,67.9,35.1)
    v=g.span_pN
    a.fill_between(v,g.max_unconditional_change,0,color=teal,lw=0,alpha=.14)
    a.plot(v,g.max_unconditional_change,color=teal,lw=1.45)
    a.plot(v,g.conditional_change,color=violet,ls=(0,(3,2)),lw=1.55)
    a.plot(v,g.long_weight_change,color=red,lw=1.05)
    a.vlines(1,0,.49,lw=.65,color=gray,ls=(0,(1.5,2)))
    for key,col,mk in [('conditional_change',violet,'D'),('max_unconditional_change',teal,'s')]:
        a.scatter(1,g[key][v==1].iloc[0],s=17,c=col,marker=mk,ec='white',lw=.35,zorder=4)
    style(a,r'Span about crossover $\Delta F$ (pN)','Probability change',[0,.25,.5,.75,1],[0,1,2,3,4,5,6],(0,6),(0,1.04))

    a.text(3.60,.65,'All labels',color=teal,size=6.9);a.text(1.32,.94,'Conditional',color=violet,size=6.85)
    tag(a,(3.45,.26),(3.1,np.interp(3.1,v,g.long_weight_change)),'Long',red,size=6.65)
    f.add_artist(Line2D([.003,.995],[1-107.55/165]*2,transform=f.transFigure,c=light,lw=.56))
    panel(f,0,112,'e','Shared geometry at 0–20 pN')
    panel(f,88,112,'f','Excess cAMP after 30 s')
    a=ax(f,13.5,119,68,34);v=tbl('joint_01_local')
    a.plot(v.force_pN,v.slope_Bell_pNinv,c=blue,lw=1.5)
    a.plot(v.force_pN,v.fixed_mean_bound_pNinv,c=teal,lw=1.45)
    a.fill_between(v.force_pN,0,v.fixed_mean_bound_pNinv,color=teal,alpha=.11,lw=0)
    a.vlines(11.394843,.022174,.136347,color=red,lw=.9,ls=(0,(2,2)))
    a.text(12,.068,'6.15×',color=red,fontsize=7.1,weight='bold')
    tag(a,(1.,.131),(8.96,np.interp(8.96,v.force_pN,v.slope_Bell_pNinv)),'Bell example',blue)
    tag(a,(1.,.048),(6.9,np.interp(6.9,v.force_pN,v.fixed_mean_bound_pNinv)),'Bound',teal)
    style(a,'Common force (pN)',r'Slope (pN$^{-1}$)',[0,.05,.1,.15],[0,5,10,15,20],(0,20),(-.002,.156))
    a=ax(f,102,119,68,34);v=tbl('joint_10_fixed_baseline_window')
    for fld,col in [('Bell_endpoint_30s_nM',blue),('baseline_free_TV_30s_nM',violet),('bound_endpoint_30s_nM',teal)]:
        a.plot(v.force_pN,v[fld],color=col,lw=1.55)
    tag(a,(9.43,9.35),(14.8,np.interp(14.8,v.force_pN,v.Bell_endpoint_30s_nM)),'Bell',blue,size=6.4)
    a.text(11.25,.685,'Fixed baseline',color=teal,size=6.65)
    a.annotate('Free baseline',xy=(17,np.interp(17,v.force_pN,v.baseline_free_TV_30s_nM)),xytext=(19.4,4.86),ha='right',fontsize=6.75,color=violet,
                   arrowprops=dict(arrowstyle='-',color=violet,lw=.6))
    style(a,'Common force (pN)',r'$\Delta c$ at 30 s (nM)',[0,2,4,6,8,10],[0,5,10,15,20],(0,20),(-.32,10.28))
    zc=inset(a,[.128,.525,.275,.375])
    zc.plot(v.force_pN,v.bound_endpoint_30s_nM,c=teal,lw=1.04)
    zc.set(xlim=(0,20.75),ylim=(-.006,.223),xticks=[0,10,20],yticks=[0,.1,.2])
    zc.set_yticklabels(['0','0.1','0.2'])
    zc.text(.04,.89,'Fixed',transform=zc.transAxes,va='top',fontsize=6.12)
    zc.scatter([10,20],np.interp([10,20],v.force_pN,v.bound_endpoint_30s_nM),s=9,
               c=teal,ec='white',lw=.35,zorder=4)
    save(f,'Fig4_conditioning')

def fig7():
    f=canvas(172);t=tbl('F7_traces');q=tbl('F7_rate_clocks');s=info('signaling')
    panel(f,0,3,'a','Shared equilibrium')
    panel(f,58.5,3,'b','Three relaxation laws')
    panel(f,117,3,'c','Two pulse orders')
    a=ax(f,11.5,12,44,35);b=ax(f,70,12,44,35)
    for k,col,ls,label in [('both',blue,'-','Bell rates'),('clock',teal,(0,(4,2)),'Constant'),('affine',orange,(0,(1,2)),'Affine')]:
        z=q[q.model==k]
        if k=='both':
            a.plot(z.f_pN,z.p_eq,c=navy,lw=1.5)
            a.scatter([6,12],[s['6']['p_eq'],s['12']['p_eq']],color=[teal,red],ec='white',lw=.45,s=20,zorder=3)
        b.plot(z.f_pN,z.tau_s,color=col,ls=ls,lw=1.4,label=label)
    for f0,co,pt in [(6,teal,(1.6,.28)),(12,red,(6.9,.78))]:
        tag(a,pt,(f0,s[str(f0)]['p_eq']),str(f0)+' pN',co)
    tag(b,(.72,10.1),(6.1,float(np.interp(6.1,q[q.model=='both'].f_pN,q[q.model=='both'].tau_s))),'Bell',blue)
    b.text(15.75,8.24,'Affine',color=orange,fontsize=7.0)
    b.text(5.85,.55,'Constant',color=teal,fontsize=7.0)
    style(a,r'Receptor force $f$ (pN)',r'Occupancy $p_{\rm eq}$',[0,.25,.5,.75,1],[0,5,10,15,20],(0,20),(-.02,1.04))
    style(b,r'Receptor force $f$ (pN)',r'$\tau$ (s)',[0,3,6,9,12],[0,5,10,15,20],(0,20),(0,12))
    a=ax(f,128.5,12,43.2,35)
    a.step([-5,0,60,80,90],[0,6,12,0,0],where='post',color=blue,lw=1.55)
    a.step([-5,0,20,80,90],[0,12,6,0,0],where='post',color=red,ls=(0,(3,2)),lw=1.5)
    style(a,'Time (s)','Force (pN)',[0,6,12],[0,20,40,60,80],(-5,90),(-.45,15.6))
    a.text(1.5,13.3,'High first',color=red,fontsize=6.7)
    a.text(52,13.3,'Low first',color=blue,fontsize=6.7)
    a.axvspan(20,60,color='#E9EFF4',lw=0,zorder=0)
    a.text(40,3.35,'6 pN',ha='center',size=6.35)
    panel(f,0,61,'d','Bell response and recovery')
    panel(f,58.5,61,'e','Area through recovery')
    panel(f,117,61,'f','Order contrast across forces')
    a=ax(f,11.5,71,44,38);b=ax(f,70,71,44,38)
    a.axvspan(80,160,color='#F0F3F6',lw=0)
    for j,(order,col,mk,ls) in enumerate([('LH',blue,'o','-'),('HL',red,'^',(0,(3,2)))]):
        sub=t[(t.model=='both')&(t.order==order)]
        a.plot(sub.t_s,sub.cAMP_nM,color=col,lw=1.29,ls=ls)
        peak=sub.loc[sub.cAMP_nM.idxmax()]
        a.scatter(peak.t_s,peak.cAMP_nM,marker=mk,s=19,c=col,ec='white',lw=.4,zorder=4)
        for k,typ in enumerate(['both','clock','affine']):
            u=s[typ]['LH_nM_s'];v=s[typ]['HL_nM_s']
            b.plot([k-.13,k+.13],[u,v],color=gray,lw=.85,zorder=1)
            b.scatter(k-.13+2*j*.13,[u,v][j],s=21,c=col,marker=mk,lw=.4,ec='white',zorder=3)
    a.text(124,4.055,'Recovery',ha='center',color=gray,fontsize=6.9)
    style(a,'Time (s)',r'$\Delta$[cAMP] (nM)',[0,1,2,3,4],[0,40,80,120,160],(0,160),(-.075,4.46))
    style(b,'',r'$A_c$ (nM s)',[100,110,120,130,140,150],None,(-.5,2.5),(98,157))
    caxis(b,['Bell','Constant','Affine'])
    b.text(.08,101.6,'108.7',ha='center',size=6.75,color=blue)
    b.text(.10,131.2,'127.8',ha='center',size=6.75,color=red)
    b.text(1,148.9,'144.8',ha='center',size=6.75)
    b.text(2,125.5,'121.2',ha='center',size=6.75)
    f.legend(handles=[dotkey(blue,'o','Low first',5),dotkey(red,'^','High first',5.5)],loc='center',bbox_to_anchor=(.36,1-66/172),ncol=2,fontsize=7)
    a=ax(f,128.5,71,35,38)
    z=tbl('F7_force_contrasts').pivot(index='f2_pN',columns='f1_pN',values='difference_nM_s')
    im=a.imshow(z,origin='lower',extent=(.25,20.25,.25,20.25),cmap=div,aspect='auto',vmin=-85,vmax=85,interpolation='none')
    a.plot([.5,20],[.5,20],lw=.55,ls=(0,(2,2)),color=gray)
    a.scatter(6,12,s=22,edgecolor=ink,facecolor='white',lw=.87,zorder=5)
    tag(a,(1.4,7.6),(6,12),f'{z.loc[12,6]:.2f}',navy,size=6.25,bold=True,back=True)
    style(a,r'$f_1$ for 60 s (pN)',r'$f_2$ for 20 s (pN)',[5,10,15,20],[5,10,15,20])
    colorbar(f,im,165.2,71,1.85,38,'',[-80,-40,0,40,80],True)
    txt(f,146.6,66.3,r'$A_{12}-A_{21}$ (nM s)',ha='center',fontsize=7)
    panel(f,0,124,'g','Append the same probe')
    panel(f,58.5,124,'h','Probe response at 10 pN')
    panel(f,117,124,'i','Estimating τ with noise')
    a=ax(f,11.5,131,44,29)
    a.step([-5,0,60,80,110,130],[0,6,12,10,0,0],where='post',color=blue,lw=1.4)
    a.step([-5,0,20,80,110,130],[0,12,6,10,0,0],where='post',color=red,ls=(0,(3,2)),lw=1.35)
    a.axvspan(80,110,color=teal,alpha=.12,lw=0,zorder=0)
    a.text(95,13.3,'10 pN',ha='center',size=6.65,color=teal)
    style(a,'Time (s)','Force (pN)',[0,6,12],[0,40,80,120],(-5,130),(-.3,15.6))

    a=ax(f,70,131,44,29);b=ax(f,128.5,131,43.2,29)
    for typ,col,ls in [('both',blue,'-'),('affine',orange,(0,(1,2))),('clock',teal,(0,(4,2)))]:
        z=tbl('F7_duration_probe');z=z[z.model==typ]
        a.plot(z.t3_s,z.extra_contrast_nM_s,c=col,ls=ls,lw=1.5)
    zh=tbl('joint_07_full_area');z=zh[(zh.model=='Bell')&zh.duration_s.isin([5,10,15])]
    a.scatter(z.duration_s.iloc[:2],z.J_nM_s.iloc[:2],s=22,c=blue,lw=.52,ec='white',zorder=4)
    a.scatter(15,z.J_nM_s.iloc[2],s=23,marker='D',facecolor='white',edgecolor=blue,lw=.95,zorder=4)
    a.text(28.5,31.8,'Bell',color=blue,size=6.8)
    tag(a,(1.2,37.4),(15.,z.J_nM_s.iloc[2]),'15 s',blue,size=6.4)
    a.text(18,16,'Affine',color=orange,size=6.8)
    a.text(17,3.25,'Constant',color=teal,size=6.8)
    style(a,'Probe duration (s)',r'$J(t)$ (nM s)',[0,10,20,30,40],[0,10,20,30,40],(0,42),(-2,43))
    d=tbl('joint_09_noise');k=d[d.sigma_area_nM_s==1.]
    b.plot(k.t_s,k.valid_fraction*100,c=gray,lw=1.3,marker='s',ms=3.55,mec='white',mew=.4)
    b.plot(k.t_s,k.joint_valid_within_20pct*100,c=blue,lw=1.4,marker='o',ms=3.8,mec='white',mew=.4)
    b.text(9.3,83.5,'Valid ratio',color=gray,fontsize=6.45)
    b.text(11.,16.,'Within 20%',color=blue,fontsize=6.55)
    best=k.loc[k.joint_valid_within_20pct.idxmax()]
    tag(b,(18.75,35),(best.t_s,best.joint_valid_within_20pct*100),f'{best.joint_valid_within_20pct:.2%}',blue,bold=True,back=True)
    style(b,'Shorter probe (s)','Simulations (%)',[0,25,50,75,100],[0,10,20,30],(0,31),(-3,108))
    save(f,'Fig7_order')
if __name__=='__main__':
    fig2();fig3();fig4();fig7()
