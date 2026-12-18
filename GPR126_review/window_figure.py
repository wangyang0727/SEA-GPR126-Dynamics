"""Quantitative grid for the editorial review, 183 by 156 mm.
Claim: the same readout contour separates shifts of the long-hold boundary from
transient effects and from a continuous, endpoint-matched Bell perturbation.
Columns 1 and 2 show the full concentration field under contrasting designs.
Column 3 adds the common reference and enlarges the threshold crossings.
All seven fields are deterministic predictions from initial zero-force equilibrium.
No sample size, biological replication, statistical test or experimental detection limit.
Run after audit_kinetics.py. Requires the plotting dependencies in requirements.txt.
"""
import csv,gzip,json,os
from pathlib import Path
import numpy as np
from scipy.linalg import expm
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.ticker import NullLocator
import matplotlib.patheffects as pe
import fitz
from PIL import Image
from xml.etree import ElementTree
import hashlib
PATH=Path(__file__).resolve().parent
DATA=PATH/'results'
FIG=PATH/'figures'
FIG.mkdir(exist_ok=True)
def readrows(fname):
    with (DATA/fname).open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
fgrid=readrows("force_scan.csv"); tgrid=readrows('window_contours.csv'); windows=readrows('windows.csv')
def group(rows,key):
    return [v for v in rows if (v['family'],float(v['setting']))==key]
panel_keys=[[('ratio',.9),('ratio',1.1)],[('speed',.5),('speed',2.)],[('piecewise',-.6),('piecewise',.6)]]
ref=('ratio',1.)
settings=[ref]+sum(panel_keys,[])
def column(r,field):return np.array([float(x[field]) for x in r])
def check(key):
    r=group(fgrid,key)
    f=column(r,'force_pN');tt=column(r,'tau_s');c=column(r,'dC_inf_nM')
    assert np.allclose(f,np.linspace(0.,20.,201))
    if key[0]=='piecewise': assert np.allclose(column(r,'ku_per_s')[[0,-1]],[.001,1])
    return r,f,tt,c
A,B,tau_ref,c_ref=check(ref)
for q in [('speed',1.),('piecewise',0.)]:
    _,_,t,c=check(q)
    np.testing.assert_allclose(t,tau_ref,rtol=1e-10)
    np.testing.assert_allclose(c,c_ref,rtol=1e-10)
time=np.unique(np.r_[np.geomspace(.1,1000,161),30.])
t30=np.argmin(abs(time-30))
force=B
def field(key):
    rec,x,tau,plateau=check(key)
    mat=np.zeros((x.size,5,5))
    mat[:,0,0]=-1/tau
    for j,g in enumerate([.5,.5,1.,10.],1):
        mat[:,j,j]=-1/g;mat[:,j,j-1]=1/g
    v=np.empty((time.size,x.size))
    for i,sec in enumerate(time):
        v[i,:]=plateau*(1-expm(mat*sec)[:,-1,:].sum(axis=1))
    np.testing.assert_allclose(v[t30,:],column(rec,'dC_30s_nM'),atol=5e-9,rtol=1e-9)
    assert v.min()>-1e-11 and v.max()<=10.
    assert np.min(np.diff(v,axis=0))>-1e-10
    assert np.min(np.diff(v,axis=1))>-1e-9
    return v
def contour(key):
    x=[[float(r['force_pN']),float(r['T_for_1nM_s'])] for r in group(fgrid,key) if r['T_for_1nM_s']!='not_reached']
    x+=[[float(r['F_for_1nM_pN']),float(r['time_s'])] for r in group(tgrid,key) if r['F_for_1nM_pN']!='not_reached']
    x+=[[float(r['F_30s_pN']),30.] for r in group(windows,key) if float(r['target_nM'])==1.]
    x=np.array(sorted(x,key=lambda a:-a[1]))
    assert np.all(np.diff(x[:,0])>=-1e-6)
    return x
fields={k:field(k) for k in settings};paths={k:contour(k) for k in settings}
keys=['ref','ratio_0p9','ratio_1p1','speed_0p5','speed_2','epsilon_minus0p6','epsilon_plus0p6']
with gzip.GzipFile(str(DATA/'maps_nM.csv.gz'),'wb',mtime=0,compresslevel=7) as out:
    out.write(('time_s,force_pN,'+','.join(keys)+'\n').encode('ascii'))
    for i,t in enumerate(time):
        out.write((''.join(('%0.12g,%.1f,'%(t,f))+','.join('%.10g'%fields[k][i,j] for k in settings)+'\n' for j,f in enumerate(force))).encode('ascii'))
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],'svg.fonttype':'none',
                     'pdf.fonttype':42,'svg.hashsalt':'sea_review_01','font.size':7,'axes.linewidth':.63,
                     'axes.spines.right':False,'axes.spines.top':False,'legend.frameon':False,
                     'xtick.major.width':.55,'ytick.major.width':.55,'xtick.major.size':2.4,'ytick.major.size':2.4,
                     'xtick.major.pad':2.5,'ytick.major.pad':2.5,'axes.labelpad':3.3})
sea='#00756E';refblue='#2959B2';amb='#BF501C';ink='#14384E';muted='#50697B'
cm=LinearSegmentedColormap.from_list('sea_window',[(0.,'#FCFCF6'),(.095,'#D4EFE9'),(.28,'#85D6CD'),(.52,'#3CA6C3'),(.75,'#4276B6'),(1.,'#53379C')],N=256)
lum=np.dot(cm(np.linspace(0,1,256))[:,:3],[.2126,.7152,.0722])
assert np.all(np.diff(lum)<0)
fig=plt.figure(figsize=(183/25.4,156/25.4),dpi=150)
X=[.081,.395,.709]; ww=.261
Y=[.704,.417,.130];hh=.198
title=[[r'Ratio slope   $a=0.9$',r'Ratio slope   $a=1.1$','Threshold at fixed relaxation'],
       [r'Rate scale   $s=0.5$',r'Rate scale   $s=2$','Threshold at fixed occupancy'],
       [r'Steeper above 10 pN   $\epsilon=-0.6$',r'Steeper below 10 pN   $\epsilon=+0.6$','Threshold at fixed endpoints']]
for i,ks in enumerate(panel_keys):
    for j in range(3):
        ax=fig.add_axes([X[j],Y[i],ww,hh])
        ax.set_yscale('log')
        if j<2:
            key=ks[j]
            pc=ax.pcolormesh(force,time,fields[key],cmap=cm,norm=Normalize(0,10),shading='nearest',
                             rasterized=True,linewidth=0,antialiased=False)
            ax.set(xlim=(0,20),ylim=(.1,1000),xticks=[0,5,10,15,20],yticks=[.1,1,10,100,1000],
                   yticklabels=['0.1','1','10','100','1000'])
            ax.plot(*paths[key].T,color=ink,lw=1.05,path_effects=[pe.Stroke(linewidth=2.3,foreground='white'),pe.Normal()])
        else:
            ax.set(xlim=(5,20),ylim=(3,100),xticks=[5,10,15,20],yticks=[3,10,30,100],
                   yticklabels=['3','10','30','100'])
            ax.axvline(10,color='#8199A4',lw=.58,ls=(0,(3,2)))
            ax.axhline(30,color='#8199A4',lw=.58,ls=(0,(3,2)))
            for choose,col,mark in zip([ks[0],ref,ks[1]],[sea,refblue,amb],['o','s','^']):
                points=paths[choose]
                ax.plot(*points.T,color=col,lw=1.16)
                row=next(r for r in group(windows,choose) if float(r['target_nM'])==1.)
                ax.plot([float(row['F_30s_pN'])],[30],marker=mark,ms=4.0,mew=.5,mec='white',mfc=col,ls='none')
        ax.yaxis.set_minor_locator(NullLocator())
        ax.tick_params(labelsize=6.6,colors=ink)
        for spine in ax.spines.values():spine.set_edgecolor(ink)
        if j==0:ax.set_ylabel('Hold duration (s)',fontsize=7.1,color=ink)
        if i==2:ax.set_xlabel('Receptor tension (pN)',fontsize=7.1,color=ink)
        fig.text(X[j]-.050,Y[i]+hh+.021,'abcdefghi'[i*3+j],fontsize=9.4,color=ink,weight='bold',va='baseline')
        fig.text(X[j]-.002,Y[i]+hh+.021,title[i][j],fontsize=7.6,color=ink,weight='bold',va='baseline')
cb=fig.colorbar(pc,cax=fig.add_axes([.089,.032,.315,.015]),orientation='horizontal',ticks=[0,2,4,6,8,10])
cb.outline.set_edgecolor('#879FAD');cb.outline.set_linewidth(.5);cb.ax.tick_params(labelsize=6.5,colors=ink,length=1.75,pad=2)
fig.text(.246,.057,'ΔcAMP (nM)',fontsize=7.15,color=ink,ha='center')
fig.text(.48,.052,'1 nM contour',fontsize=7.15,color=ink,va='center',weight='bold')
fig.add_artist(mpl.lines.Line2D([.441,.47],[.052,.052],color=ink,transform=fig.transFigure,lw=1.15))
for xx,col,mark,lab in zip([.642,.76,.886],[sea,refblue,amb],['o','s','^'],['Left','Reference','Middle']):
    fig.add_artist(mpl.lines.Line2D([xx,xx+.028],[.052,.052],color=col,transform=fig.transFigure,lw=1.05))
    fig.add_artist(mpl.lines.Line2D([xx+.014],[.052],color=col,marker=mark,mec='white',mew=.48,ms=4.5,transform=fig.transFigure))
    fig.text(xx+.035,.052,lab,va='center',fontsize=7,color=ink)
fig.text(.441,.019,'Symbols mark the 30 s threshold. The right column shows an enlarged view.',fontsize=6.95,color=muted)
for ext,dpi in [('svg',450),('pdf',600),('png',350)]:
    fig.savefig(FIG/f'windows.{ext}',dpi=dpi,facecolor='white',metadata={'Creator':'SEA kinetic model comparison'} if ext!='png' else None)
plt.close(fig)
pdf=fitz.open(FIG/'windows.pdf');pg=pdf[0];t=pg.get_text()
assert 'Hold duration' in t and 'Reference' in t and len(pg.get_images())>=6
assert len([el for el in ElementTree.parse(FIG/'windows.svg').iter() if el.tag.endswith('}text')])>65
bb=pg.rect;areas={k:float(v) for k,v in zip(('min','max'),[min(v.min() for v in fields.values()),max(v.max() for v in fields.values())])}
qa={'size_mm':[round(bb.width*25.4/72,2),round(bb.height*25.4/72,2)],'table_rows':int(time.size*force.size),'unique_model_fields':7,
    'concentration_range_nM':areas,'monotone_color_luminance':True,'monotone_force_and_time_on_grid':True,'raster_images':len(pg.get_images()),
    'svg_live_text':True,'threshold_reference_nM':1,'tolerance_30s_nM':5.e-9,'sha256_map_data':hashlib.sha256((DATA/'maps_nM.csv.gz').read_bytes()).hexdigest()}
(FIG/'map_checks.json').write_text(json.dumps(qa,indent=2),encoding='utf-8')
print(qa)
im=pg.get_pixmap(matrix=fitz.Matrix(2.15,2.15),alpha=False); im.save(FIG/'preview.png')
pdf.close()

