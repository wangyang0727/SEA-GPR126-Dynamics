"""Supplementary panels for geometry, structural projections, PMF and signaling."""
from art import *
def figS1():
    f=canvas(172)
    for k,x,y,name in [('a',0,3,'Terminal strands across 120 residue pairs'),('b',88,3,'Screened set among five-link combinations'),
                       ('c',0,58,'Anchor width and cross-links'),('d',88,58,'C-terminal anchor scan with residues 505–570')]:panel(f,x,y,k,name)
    d=tbl('F2_cross_strand_response');a=ax(f,14,9.3,52,35.9)
    im=a.imshow(d.pivot(index='i',columns='j',values='r2')*100,extent=[494.5,504.5,412.5,400.5],
         norm=LogNorm(vmin=1e-6,vmax=100),aspect='auto',cmap=norm,interpolation='none')
    sel=d[d.selected==1]
    a.scatter(sel.j,sel.i,c='none',ec='white',s=27,marker='o',lw=1.9)
    a.scatter(sel.j,sel.i,c='none',ec=navy,s=27,marker='o',lw=.88)
    style(a,'C-terminal residue','N-terminal residue',[401,403,405,407,409,411],[495,497,499,501,503])
    cb=colorbar(f,im,68,9.3,2.1,35.9,r'$r^2$ (%)',[1e-6,1e-4,1e-2,1,100],True)
    cb.ax.minorticks_off()
    z=tbl('S1_geometry_control');a=ax(f,100,9.3,71.5,35.9)
    ed=np.geomspace(1e-4,10,51)
    counts,_,_=a.hist(z.r2*100,bins=ed,color='#729DBF',ec='white',lw=.35)
    assert counts.sum()==len(z)
    xx=100*z[z.screen==1].r2.iloc[0]
    a.axvline(xx,c=red,lw=1.3)
    axislog(a,'x')
    tag(a,(.003,735),(xx,625),f'Screened set\n{xx:.3f}%',red,size=6.55)
    a.text(.00069,944,f'{len(z):,} combinations',va='top',fontsize=6.6)
    style(a,r'Joint $R^2$ (%)','Combinations',None,[.001,.01,.1,1,10],(.0004,10),None)
    a=ax(f,14,68.4,66,34.5);d=tbl('F2_elastic_sensitivity')
    for j,(rc,g) in enumerate(d.groupby('rc_nm')):
        for u,q in g.groupby('drop_direct_3x3'):
            v=q.groupby('anchor_size').fraction_shared.median()*100
            if not u:a.plot(v.index,v,c=colors[j],marker=sty[j],ls='-',ms=4,mew=.45,mec='white',lw=1.1)
            else:a.scatter([3],v,c='white',ec=colors[j],marker=sty[j],s=29,lw=.8,zorder=5)
    style(a,'Residues per anchor',r'Joint $R^2$ (%)',[0,.5,1,1.5,2],[1,2,3,4,5],(.75,5.25),(-.045,2.55))
    a=ax(f,103,68.4,68.5,34.5)
    z=tbl('F2_anchor_interface')
    for j,(k,q) in enumerate(z.groupby('rc_nm')):
        a.plot(q.anchor_start,q.fraction_shared*100,c=colors[j],marker=sty[j],markevery=[0,22,47,66],ms=3.8,mew=.45,mec='white',lw=1.1)
    axislog(a)
    style(a,'C-terminal anchor start',r'Joint $R^2$ (%)',[.0001,.001,.01,.1,1],[502,524,546,568],(501,569),(.000015,3))
    keyrow(f,132.2,63.4,[dotkey(col,sty[j],f'{v} nm',4.7) for j,(col,v) in enumerate(zip(colors,['1.0','1.2','1.5']))])
    keyrow(f,45,63.4,[dotkey(navy,'o','All links'),dotkey('white','o','Direct links removed',edge=navy)])
    panel(f,0,114,'e','Interface energy after link deletion')
    panel(f,88,114,'f','Direct contribution of the anchors')
    a=ax(f,14,121.5,66,36.8)
    b=ax(f,103,121.5,68.5,36.8)
    for j,(k,q) in enumerate(z.groupby('rc_nm')):
        for box,field in [(a,'interface_after_deletion'),(b,'direct_energy')]:
            if not j:guide(box,'x',524)
            box.plot(q.anchor_start,q[field]*100,c=colors[j],marker=sty[j],markevery=[0,22,47,66],ms=3.8,mew=.45,mec='white',lw=1.05)
    style(a,'C-terminal anchor start','Interface energy (%)',[0,15,30,45,60],[502,524,546,568],(501,569),(0,65))
    style(b,'C-terminal anchor start','Direct anchor energy (%)',[0,20,40,60,80],[502,524,546,568],(501,569),(-1,87))
    tag(b,(535,72),(524,float(100*z[(z.rc_nm==1)&(z.anchor_start==524)].direct_energy.iloc[0])),'Anchor 524',blue)
    save(f,'FigS1_network')
def figS2():
    f=canvas(112);d=tbl('F2_pair_means');z=tbl('S2_relative_changes');cr=tbl('F2_cross_band')
    for k,x,y,name in [('a',0,3,'Extension offsets by restraint centre'),('b',88,3,'Relative changes in secondary structure'),
                       ('c',0,59,'Minimum extension dispersion'),('d',88,59,'Contact and β contrasts')]:panel(f,x,y,k,name)
    a=ax(f,12.3,9.6,69.8,36.2);b=ax(f,101,9.6,69.8,36.2)
    xx=np.arange(12);labels=[f'{v:g}' for v in d.centre_nm]
    for q in [a,b]:
        q.axvline(6.5,color=light,lw=.7,ls=(0,(3,2)))
        q.set_xticks(xx,labels,rotation=45,ha='right',rotation_mode='anchor',fontsize=6.45)
        q.tick_params(axis='x',pad=1)
        q.set_xlim(-.6,11.65)
    a.bar(xx,d.offset_nm*1000,width=.6,color=[blue]*7+[orange]*5)
    for q in [a,b]:q.axvspan(6.51,11.65,fc='#FBF4EA',ec='none',zorder=-1)
    for ij in (5,8):
        q=d.offset_nm.iloc[ij]*1000
        a.text(ij,q+2.7,f'{q:.0f}',ha='center',fontsize=6.4)
    a.text(-.25,98,'Short range',fontsize=6.45)
    a.text(7.05,98,'Long range',fontsize=6.45)
    style(a,'Restraint centre (nm)',r'$\bar{\xi}_{\rm B}-\bar{\xi}_{\rm A}$ (pm)',[0,25,50,75,100],yl=(0,110))
    b.bar(xx-.19,z.relative_fb*100,width=.38,color=teal,label='β structure')
    b.bar(xx+.19,z.relative_fa*100,width=.38,color=violet,label='α helices')
    style(b,'Restraint centre (nm)','Decrease from A to B (%)',[0,20,40,60,80],yl=(0,94));legend(b,'upper left')
    a=ax(f,15.2,66,66.4,33.6)
    for k,col,mk,lab in [('Q',navy,'o','Contacts'),('fb',teal,'s','β structure')]:
        q=cr[cr.metric==k]
        a.scatter(q.xi_A_nm-q.xi_B_nm,q.required_rss_sd_nm,color=col,marker=mk,s=13,ec='white',lw=.35,label=lab)
    style(a,r'Separation of means (nm)',r'Required $\sqrt{s_A^2+s_B^2}$ (nm)',[.8,1.0,1.2,1.4,1.6],[2.8,3,3.2,3.4,3.6],(2.7,3.75),(.735,1.61))
    legend(a,'lower right',ncol=2,fontsize=6.35)
    for key,col,pt in [('Q',navy,(2.77,.86)),('fb',teal,(3.525,.9))]:
        g=cr[cr.metric==key];row=g.loc[g.required_rss_sd_nm.idxmin()]
        tag(a,pt,(row.xi_A_nm-row.xi_B_nm,row.required_rss_sd_nm),f'{row.required_rss_sd_nm:.3f}',col,back=True,size=6.15)
    a=ax(f,101,66,69.8,33.6)
    for k,c,mk,lab in [(slice(0,7),blue,'o','1.4–2.0 nm'),(slice(7,12),orange,'s','4.8–5.1 nm')]:
        g=d.iloc[k]
        a.scatter(g.contrast_Q,g.contrast_fb,c=c,ec='white',lw=.45,s=21,marker=mk,label=lab)
    hit=d[d.centre_nm==4.8].iloc[0]
    tag(a,(.2,.29),(hit.contrast_Q,hit.contrast_fb),'4.80 nm',orange)
    hit=d[d.centre_nm==5.0].iloc[0]
    tag(a,(.087,.152),(hit.contrast_Q,hit.contrast_fb),'5.00 nm',orange)
    style(a,'Contact difference','β difference',[.05,.1,.15,.2,.25,.3],[.1,.15,.2,.25,.3],(.066,.325),(.035,.322))
    legend(a,'upper left')
    save(f,'FigS2_ordering')
def figS3():
    f=canvas(208)
    for k,x,y,n in [('a',0,3,'Signed gradient and smoothing'),('b',88,3,'Paired and independent endpoints'),
             ('c',0,55,'Neighbouring windows'),('d',88,55,'Time blocks above 4.8 nm'),
             ('e',0,107,'Cumulative energy difference'),('f',88,107,'Contact profiles from shared bias')]:
        panel(f,x,y,k,n)
    a=ax(f,13,9,67.8,33);z=tbl('F3_profile');band(a)
    for k,c,l,lab in [('raw_signed_kBT_nm','#8DA9BA',.9,'Raw'),('SG9_signed_kBT_nm',orange,.95,'SG9'),('smooth_signed_kBT_nm',blue,1.13,'Box7')]:
        a.plot(z.xi_nm,z[k],color=c,lw=l,label=lab)
    a.axhline(0,color=gray,lw=.55);style(a,r'$\xi$ (nm)',r'Gradient ($k_{\rm B}T$ nm$^{-1}$)',[-10,0,10,20,30,40],[1,3,5,7,9],(.5,10.5),(-12,42))
    legend(a,'upper right',ncol=3,columnspacing=.9,handlelength=1.2)
    a=ax(f,101.5,9,70,33);tb=tbl('F3_paired_secants')
    a.vlines(tb.mid_nm,tb.boot_abs_sd_kBT_nm,tb.sd_assuming_independence,lw=.78,color='#B5C5D1',zorder=0)
    for k,c,s,lab in [('sd_assuming_independence',red,'^','Ignore covariance'),('boot_abs_sd_kBT_nm',teal,'o','Paired')]:
        a.scatter(tb.mid_nm,tb[k],c=c,s=17,marker=s,ec='white',lw=.3,label=lab)
    style(a,'Interval midpoint (nm)',r's.d. ($k_{\rm B}T$ nm$^{-1}$)',xt=[1,3,5,7,9],xl=(.5,10.5))
    legend(a,'upper left')
    a=ax(f,13,61,67.8,33);z=read('05_overlap_adjacent.csv')
    band(a)
    a.plot((z.centre_left_nm+z.centre_right_nm)/2,z.overlap,lw=.65,color=gray)
    a.scatter((z.centre_left_nm+z.centre_right_nm)/2,z.overlap,s=6,c=blue,ec='white',lw=.2)
    style(a,'Window midpoint (nm)','Reported overlap',xt=[1,3,5,7,9,11],xl=(.3,11.25))
    a=ax(f,101.5,61,70,33);z=tbl('S3_block_differences')
    for j,c in enumerate(pal,1):
        a.plot(z.xi_nm,z['b'+str(j)],lw=1.09,color=c,label=f'{j}')
    a.axhline(0,color=gray,lw=.6)
    style(a,r'$\xi$ (nm)',r'Deviation (kJ mol$^{-1}$)',[-10,-5,0,5,10],[5,6,7,8,9,10],(4.75,10.5),(-11.6,13))
    legend(a,'upper right',ncol=4,handlelength=1.2,columnspacing=1.0)
    a=ax(f,13,113,67.8,32.3);z=read('12_three_batch_verdict.csv')
    a.plot(range(5),z.iloc[:,1],c=blue,lw=1.1,marker='o',ms=4,mec='white',mew=.4)
    a.axhline(81.2260217,lw=1,color=red,ls=(0,(3,2)))
    a.text(.06,82.2,'Profile in Fig. 3a',color=red,size=6.65)
    for j in (0,4):a.text(j+.06,z.iloc[j,1]+1.37,f'{z.iloc[j,1]:.2f}',size=6.4,ha='center')
    style(a,'Checkpoint label',r'$G(4.5)-G(0.5)$ (kJ mol$^{-1}$)',[80,85,90,95,100],None,(-.25,4.31),(79,100))
    caxis(a,['22 ns','42 ns','60 ns','80 ns','Final'])
    a=ax(f,101.5,113,70,32.3);q=read('09_q_profiles.csv')
    for k,di in enumerate([1.2,1.95,3,4.95]):
        z=q[(q.xi_3D_nm==di)&(q.q_native>=0)]
        a.plot(z.q_native,z.G_minus_min_kJ_mol,color=pal[k],label=f'{di:g}',lw=1.05)
    style(a,'Metadynamics contact coordinate',r'Within-slice $G$ (kJ mol$^{-1}$)',xt=[0,.2,.4,.6],xl=(0,.75))
    legend(a,'upper center',ncol=4,columnspacing=.82,handlelength=1.25,bbox_to_anchor=(.5,1.03))
    a.set_ylim(-4,a.get_ylim()[1]*1.19)
    panel(f,0,158,'g','Spring maxima by loop model')
    panel(f,88,158,'h','Rapid pulling at 1 nm per ns')
    s=read('11b_smd_per_trajectory.csv')
    a=ax(f,13.5,165,68.4,31.4)
    for j,(model,g) in enumerate(s.groupby('model')):
        vals=g.F_peak_smoothed_pN.to_numpy()
        a.scatter(j+np.linspace(-.21,.21,len(g)),vals,c=colors[j],s=18,marker=sty[j],linewidth=.36,edgecolor='white',zorder=3)
        a.plot([j-.29,j+.29],[np.median(vals)]*2,lw=1.3,color=colors[j],zorder=2)
        a.text(j,226,f'{np.median(vals):.1f}',ha='center',fontsize=6.45,weight='bold')
    a.axhline(s.F_peak_smoothed_pN.median(),lw=.8,color=gray,ls=(0,(3,2)),zorder=0)
    style(a,'Starting loop model','Peak spring force (pN)',[250,300,350,400,450],None,(-.49,2.49),(218,478))
    caxis(a,['1','2','3'])

    a=ax(f,101.5,165,70.,31.4)
    v=read('smd_median_force_extension.csv')
    a.fill_between(v.xi_nm,v.F_q25_pN,v.F_q75_pN,color=blue,alpha=.16,lw=0,label='Interquartile range')
    a.plot(v.xi_nm,v.F_median_pN,c=blue,lw=1.26,label='Median')
    legend(a,'upper right',fontsize=6.35)
    style(a,r'Extension $\xi$ (nm)','Spring force (pN)',xt=[2,4,6,8,10],xl=(2,10.4))
    save(f,'FigS3_support')


def figS4():
    f=canvas(111)
    z=tbl('S4_restrained_means'); w=tbl('S4_moment_check')
    for k,x,y,name in [('a',0,3,'Predicted minus observed extension'),('b',88,3,'Accumulated discrepancy'),
          ('c',0,58,'Consistency of adjacent moments'),('d',88,58,'Pairs bordering the seven added windows')]:
        panel(f,x,y,k,name)
    a=ax(f,14.4,9,67,36); band(a)
    a.axhline(0,color=gray,lw=.6)
    a.vlines(z.centre_nm,0,z.residual_pm,color='#8EAAC6',lw=.66,zorder=1)
    a.scatter(z.centre_nm,z.residual_pm,c=blue,s=11,ec='white',lw=.22,zorder=2)
    for x,lx,ly in [(2.,3.85,55),(2.2,4.3,33),(5.,7.65,-15)]:
        y=z.loc[np.isclose(z.centre_nm,x),'residual_pm'].iloc[0]
        point(a,x,y,0,4.1,red if x==2. else blue)
        tag(a,(lx,ly),(x,y),f'{x:.2f} nm',gray,ha='center',size=6.55)
    style(a,'Restraint centre (nm)','Mean residual (pm)',[-20,0,20,40,60],[1,3,5,7,9],(.6,10.4),(-22,62))
    a=ax(f,102,9,69,36)
    x=z.centre_nm
    a.axhline(0,color=gray,lw=.6)
    a.plot(x,z.integrated_residual_kJ_mol,lw=1.4,c=blue)
    a.plot(x,z.quadrature_error_kJ_mol,lw=1.05,c=teal,ls=(0,(3,2)))
    a.text(9.85,8.15,'Integrated residual',ha='right',size=6.85,color=blue)
    row=z.loc[z.integrated_residual_kJ_mol.idxmax()]
    point(a,row.centre_nm,row.integrated_residual_kJ_mol,0,4.5)
    tag(a,(5.22,10.94),(row.centre_nm,row.integrated_residual_kJ_mol),f'{row.integrated_residual_kJ_mol:.2f} kJ/mol',blue)
    a.text(9.85,1.68,'Quadrature control',ha='right',size=6.85,color=teal)
    style(a,'Restraint centre (nm)',r'Energy difference (kJ mol$^{-1}$)',[0,3,6,9,12],[1,3,5,7,9],(.6,10.4),(-1,12.2))
    a=ax(f,14.4,64.5,67,35)
    a.fill_between([0,5.05],[0,5.05],[0,0],color=teal,lw=0,alpha=.09)
    a.plot([0,5.05],[0,5.05],color=ink,lw=.8,ls=(0,(3,2)))
    for dist,color,marker,label in [(.10,blue,'o','0.10 nm'),(.05,red,'^','0.05 nm')]:
        g=w[np.isclose(w.spacing_nm,dist)]
        a.scatter(g.J_from_tilt,g.J_moment_floor,s=15 if dist>.05 else 22,ec='white',lw=.32,c=color,marker=marker,label=label)
    style(a,r'Implied divergence $J$','Moment lower bound',[0,1,2,3,4,5],[0,1,2,3,4,5],(-.04,5.1),(-.04,5.1))
    legend(a,'upper left',ncol=2,columnspacing=.55,handlelength=1.1)
    a.text(4.83,.56,'Meets bound',color=teal,size=6.6,ha='right')
    flagged=w[w.flag==1];row=flagged.loc[flagged.excess.idxmax()]
    tag(a,(.47,3.92),(row.J_from_tilt,row.J_moment_floor),f'{len(flagged)} flagged pairs',red,size=6.4)
    a=ax(f,102,64.5,69,35)
    g=w[np.isclose(w.spacing_nm,.05)].reset_index(drop=True)
    a.axhline(0,color=ink,lw=.7)
    assert len(g)==14 and np.allclose(g.centre_right_nm.iloc[::2],g.centre_left_nm.iloc[1::2])
    for j,c,label in [(0,blue,'Left pair'),(1,orange,'Right pair')]:
        v=g.iloc[j::2]
        xp=np.arange(7)+.13*(2*j-1)
        a.vlines(xp,0,v.excess,lw=1.12,colors=c)
        a.plot(xp,v.excess,ls='none',marker=['o','s'][j],ms=4.5,color=c,label=label,mec='white',mew=.38,zorder=4)
    style(a,'Added centre (nm)',r'Lower bound minus $J$',[-.5,0,.5,1],None,(-.55,6.55),(-.72,1.17))
    caxis(a,[f'{v:.2f}' for v in g.centre_right_nm.iloc[::2]])
    legend(a,'upper left',ncol=2,columnspacing=.76,handlelength=1.3)
    save(f,'FigS4_windows')


def figS5():
    f=canvas(111)
    for k,x,y,n in [('a',0,3,'Sensitivity at equal response'),('b',88,3,'Exact and guaranteed slope gaps'),
                    ('c',0,58,'Sensitivity to the upper endpoint'),('d',88,58,'Profile shape and interval selection')]:
        panel(f,x,y,k,n)
    a=ax(f,13.3,9.5,68.5,35);z=tbl('F4_tilt')
    x=z.force_pN;r=z.cond_slope_per_pN;b=z.matched_mean_bound
    a.plot(x,r,color=violet,lw=1.45,ls=(0,(3,2)),label='Conditional')
    a.plot(x,b,color=teal,lw=1.3,label='Matched bound')
    a.fill_between(x,r,b,color=violet,alpha=.13,lw=0)
    style(a,r'$F$ (pN)',r'Slope (pN$^{-1}$)',[0,.1,.2,.3,.4,.5],[35,37,39,41,43],(34,43),(0,.69))
    mid=info('landscape')['midpoint'];f0=mid['force_pN']
    guide(a,'x',f0)
    a.scatter(f0,mid['cond_slope_per_pN'],s=18,c=violet,marker='D',ec='white',lw=.45,zorder=4)
    a.scatter(f0,mid['half_response_bound_per_pN'],s=18,c=teal,marker='s',ec='white',lw=.45,zorder=4)
    tag(a,(34.45,.535),(f0-.24,np.interp(f0-.24,x,r)),'Conditional',violet)
    tag(a,(40.05,.33),(39.,np.interp(39.,x,b)),'Matched bound',teal)
    a=ax(f,101,9.5,70,35)
    a.plot(x,r-b,color=navy,label='Exact gap')
    a.plot(x,z.minimum_gap,color=orange,lw=1.35,label='Guaranteed gap')
    a.fill_between(x,z.minimum_gap,0,color=orange,lw=0,alpha=.15)
    style(a,r'$F$ (pN)',r'Slope gap (pN$^{-1}$)',[0,.1,.2,.3],[35,37,39,41,43],(34,43),(0,.362))
    guide(a,'x',f0)
    tag(a,(35,.26),(38.07,np.interp(38.07,x,r-b)),'Exact gap',navy)
    tag(a,(39.74,.144),(39.03,np.interp(39.03,x,z.minimum_gap)),'Lower bound',orange)
    a=ax(f,13.3,64.5,68.5,34.5);z=tbl('S5_support_controls').query('left_nm==.5')
    a.plot(z.right_nm,z.half_enrichment,c=violet,marker='D',ms=4,mec='white',mew=.4)
    a.axhline(1,color=gray,ls=(0,(3,2)),lw=.7)
    style(a,'Upper support limit (nm)','Conditional / matched bound',[1,3,5,7,9],[9,9.5,10,10.5],(8.94,10.57),(.4,9.6))
    tag(a,(9.21,8.97),(z.right_nm.iloc[0],z.half_enrichment.iloc[0]),f'{z.half_enrichment.iloc[0]:.2f}×',violet)
    tag(a,(10.22,4.05),(z.right_nm.iloc[-1],z.half_enrichment.iloc[-1]),f'{z.half_enrichment.iloc[-1]:.2f}×',violet)
    a.text(9.04,1.29,'Equal slopes',fontsize=6.4,color=gray)
    a=ax(f,101,64.5,70,34.5);z=tbl('S5_tilt_sensitivity').query('subdivision==1 and tilt_kJ_mol_nm==0')
    for k,group in enumerate(['narrow','reference','broad']):
        d=z[z.partition==group].sort_values('bow_kJ_mol')
        disp=np.arange(3)+(k-1)*.12
        a.scatter(disp,d.half_enrichment,c=colors[k],marker=sty[k],s=19,lw=.4,ec='white',label=['Narrow','Reference','Broad'][k])
    a.axhline(1,color=gray,ls=(0,(3,2)),lw=.7)
    style(a,r'Profile perturbation (kJ mol$^{-1}$)','Conditional / matched bound',[1,2,3,4],None,(-.45,2.45),(.5,5))
    caxis(a,['−5','0','+5'])
    legend(a,'upper center',ncol=3,columnspacing=.55,handletextpad=.2,handlelength=1.1)
    save(f,'FigS5_bound')
def figS6():
    f=canvas(161);d=tbl('S6_bell_controls')
    for k,(family,title,labels) in enumerate([('prefactor','Zero-force rate',['0.1','1','10']),
                                               ('distance','Transition distance',['0.7','1','1.3']),
                                               ('matched','Redistributed slope',['+0.6','0','−0.6'])]):
        panel(f,58.5*k,3,'abc'[k],title)
        a=ax(f,11.8+58.5*k,11,43,30)
        for j,(factor,g) in enumerate(d[d.family==family].groupby('factor',sort=False)):
            a.plot(g.f_pN,g.cAMP_30s_nM,c=colors[j],lw=1.22,label=labels[j]+('×' if k!=2 else ''))
            point(a,10,g[g.f_pN==10].cAMP_30s_nM,j,4.1)
        guide(a,'x',10)
        style(a,'Force (pN)','cAMP at 30 s (nM)' if k==0 else '',[0,2,4,6,8,10],[0,5,10,15,20],(0,20),(-.22,10.6))
        legend(a,'upper left',handlelength=1.1)
    mm=tbl('S6_hold_maps')
    for j,(eta,g) in enumerate(mm.groupby('epsilon',sort=False)):
        panel(f,58.5*j,53,'def'[j],['Steeper below 10 pN','Uniform Bell slope','Steeper above 10 pN'][j])
        a=ax(f,11.8+58.5*j,59.7,43,32.6);q=g.pivot(index='time_s',columns='force_pN',values='cAMP_nM')
        im=a.pcolormesh(q.columns,q.index,q,cmap=thermal,vmin=0,vmax=10,shading='nearest',rasterized=True)
        a.contour(q.columns,q.index,q,levels=[1,5],colors=['#566273','white'],linewidths=[.97,1.05])
        point(a,10,30,j,4.75);v=d[(d.family=='matched')&(d.factor==eta)&(d.f_pN==10)].cAMP_30s_nM.iloc[0]
        a.text(1.1,.625,'10 pN, 30 s',fontsize=6.3)
        a.text(1.1,.21,f'{v:.3f} nM',fontsize=6.95,weight='bold')
        axislog(a)
        style(a,'Force (pN)','Hold time (s)' if j==0 else '',[.1,1,10,100,300],[0,5,10,15,20],(0,20),(.1,300))
    colorbar(f,im,47,103,91.7,2.05,'',[0,2,4,6,8,10])
    txt(f,43,104,'cAMP (nM)',fontsize=7.0,ha='right')
    for j,(family,title) in enumerate([('upper','Shared low-force branch'),('lower','Shared high-force branch')]):
        panel(f,88*j,115,'gh'[j],title)
        a=ax(f,11.8+88*j,121.5,70.4,29.2)
        for l,(factor,g) in enumerate(d[d.family==family].groupby('factor',sort=False)):
            a.plot(g.f_pN,g.cAMP_30s_nM,color=colors[l],lw=1.26,label=f'{factor:g}×')
            fx=6 if j else 14
            point(a,fx,g[g.f_pN==fx].cAMP_30s_nM,l,4.25)
        a.axvspan(10 if j else 0,20 if j else 10,color='#EDF2F6',lw=0,zorder=0)
        a.axvline(10,c=gray,lw=.55,ls=(0,(2,2)))
        style(a,'Force (pN)','cAMP at 30 s (nM)',[0,2,4,6,8,10],[0,5,10,15,20],(0,20),(-.22,10.6))
        legend(a,'upper left',ncol=1,handlelength=1.3)
        a.text(10.6 if j else 5.7,6.5,'Shared',color=gray,fontsize=6.4)
    save(f,'FigS6_Bell')
def figS7():
    f=canvas(112);d=tbl('S7_histories')
    for k,x,y,t in [('a',0,3,'Equal force integrals'),('b',88,3,'Excess cAMP under time-varying force'),
                   ('c',0,58,'Spatial variation at low diffusivity'),('d',88,58,'Spatial variation at high diffusivity')]:
        panel(f,x,y,k,t)
    a=ax(f,13,9.5,68.5,35.5);b=ax(f,101,9.5,68.5,35.5)
    for k,c,lab in [('regular',blue,'Sinusoid'),('drg',red,'Mapped axon trace')]:
        z=d[d.protocol==k]
        a.plot(z.time_s,z.force_pN,c=c,lw=.98,label=lab);b.plot(z.time_s,z.cAMP_nM,c=c,lw=1.24)
        peak=z.loc[z.cAMP_nM.idxmax()];point(b,peak.time_s,peak.cAMP_nM,0 if k=='regular' else 2,c=c,ms=4.2)
        tag(b,((162,3.96) if k=='regular' else (61,3.01)),(peak.time_s,peak.cAMP_nM),f'{peak.cAMP_nM:.2f} nM',c,ha='center',size=6.35,back=True)
    style(a,'Time (s)','Receptor force (pN)',[0,3,6,9,12],[0,60,120,180,240],(0,280),(-.22,15.8))
    style(b,'Time (s)','Excess cAMP (nM)',[0,1,2,3,4],[0,60,120,180,240],(0,280),(-.055,4.4))
    legend(a,'upper left',ncol=2,fontsize=6.45)
    for box in [a,b]:box.axvspan(180,280,color='#EFF3F6',lw=0,zorder=0)
    a.text(230,6.6,'Force off',ha='center',color=gray,fontsize=6.7)
    b.text(230,3.3,'Recovery',ha='center',color=gray,fontsize=6.75)
    d=tbl('S7_diffusion')
    for j,(D,g) in enumerate(d.groupby('D_um2_s')):
        a=ax(f,13+88*j,64.5,68.5,35.5)
        for k,c,lab,ls in [('near_nM',blue,'Proximal','-'),('mean_nM',teal,'Mean',(0,(4,1.6))),('far_nM',red,'Distal','-')]:
            a.plot(g.time_s,g[k],color=c,ls=ls,lw=1.22,label=lab)
            if k=='near_nM':
                peak=g.loc[g[k].idxmax()];point(a,peak.time_s,peak[k],0,4.2)
                tag(a,((103,13.5) if not j else (98,7.45)),(peak.time_s,peak[k]),f'{peak[k]:.2f} nM',blue,size=6.45)
        style(a,'Time (s)','Excess cAMP (nM)',[0,3,6,9,12,15],[0,40,80,120,160],(0,160),(-.2,15.5))
        a.axvline(80,color=gray,ls=(0,(2,2)),lw=.6,zorder=0)
        note(a,.04,.88,r'$D='+str(D)+r'\ \mathrm{µm}^2\,\mathrm{s}^{-1}$')
        if j:legend(a,'upper right',ncol=1)
    save(f,'FigS7_spatial')
if __name__=='__main__':
    figS1();figS2();figS3();figS4();figS5();figS6();figS7()

