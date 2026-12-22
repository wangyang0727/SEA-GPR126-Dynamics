"""Shared vector art. Widths and axes positions are in mm at publication scale."""
from common import R,O,read,np,pd,json
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,to_rgb,LogNorm
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter,MaxNLocator
from matplotlib import patheffects as pe
from scipy.interpolate import CubicSpline
from pathlib import Path
F=R/'figures';Q=R/'checks'/'qa'
for q in [F,Q]:q.mkdir(parents=True,exist_ok=True)
font='Arial' if 'Arial' in {f.name for f in fm.fontManager.ttflist} else 'DejaVu Sans'
navy='#203652';blue='#215DB0';teal='#007F76';aqua='#40A2BF';red='#CF4829';orange='#D97812'
violet='#7C50A7';gray='#576A7C';light='#D3DFE9';ink='#17232F';gold='#AD7310';dkblue='#204E8A'
norm=LinearSegmentedColormap.from_list('deep', ['#FFFCEC','#D1EFD8','#87D6C0','#32A6B0','#266CAB','#46358E'],N=512)
thermal=LinearSegmentedColormap.from_list('heat',[(0,'#FFFDF5'),(.05,'#FCF3CF'),(.12,'#FBE395'),(.25,'#F6AD51'),(.42,'#EB744B'),(.60,'#D34156'),(.78,'#A13776'),(1,'#523891')],N=1024)
div=LinearSegmentedColormap.from_list('signed',['#234B9C','#4597C0','#AFDDE7','#FFFFFF','#F9CF9C','#EB864C','#B83631'],N=513)
colors=[blue,teal,red];sty=['o','s','^'];pal=[blue,orange,teal,violet]
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':[font,'DejaVu Sans'],
 'font.size':7.15,'mathtext.fontset':'custom','mathtext.rm':font,'mathtext.it':font+':italic',
 'mathtext.bf':font+':bold','mathtext.sf':font,'axes.linewidth':.56,'axes.labelsize':7.35,'axes.labelpad':2.0,
 'axes.labelcolor':ink,'axes.edgecolor':ink,'axes.spines.top':False,'axes.spines.right':False,
 'axes.titleweight':'bold','axes.titlesize':8.2,'xtick.labelsize':6.75,'ytick.labelsize':6.75,
 'xtick.color':ink,'ytick.color':ink,'xtick.major.width':.55,'ytick.major.width':.55,
 'xtick.major.size':2.15,'ytick.major.size':2.15,'xtick.major.pad':2.5,'ytick.major.pad':2.5,
 'xtick.minor.visible':False,'ytick.minor.visible':False,'xtick.direction':'out','ytick.direction':'out',
 'lines.linewidth':1.22,'lines.solid_capstyle':'round','legend.frameon':False,'legend.fontsize':6.7,
 'legend.handlelength':1.45,'legend.handletextpad':.5,'legend.labelspacing':.32,'legend.columnspacing':1.15,
 'legend.borderaxespad':.25,'legend.borderpad':.1,'text.color':ink,'pdf.fonttype':42,'ps.fonttype':42,
 'svg.fonttype':'none','svg.hashsalt':'SEA-6V55-2026','savefig.transparent':False,'pdf.compression':9,
 'figure.facecolor':'white','axes.facecolor':'white','axes.unicode_minus':True})
def tbl(name):
    return pd.read_csv(O/(name+'.csv'))
def info(name):
    return json.loads((O/(name+'_summary.json')).read_text(encoding='utf8'))
def canvas(h,wd=174):
    f=plt.figure(figsize=(wd/25.4,h/25.4));f.mm=(wd,h)
    return f
def ax(f,x,y,w,h):
    W,H=f.mm
    a=f.add_axes([x/W,1-(y+h)/H,w/W,h/H]);a.pos=(x,y,w,h);return a
def txt(f,x,y,label,**kw):
    W,H=f.mm
    return f.text(x/W,1-y/H,label,**({'va':'center','ha':'left'}|kw))
def panel(f,x,y,key,title='',dx=5):
    txt(f,x+.3,y-.1,key,weight='bold',fontsize=9.45,color='#101A26')
    if title:txt(f,x+dx+.15,y,title,fontsize=7.8,weight='bold',color=ink)
def style(a,x='',y='',yt=None,xt=None,xl=None,yl=None):
    if x:a.set_xlabel(x)
    if y:a.set_ylabel(y)
    if xt is not None:a.set_xticks(xt)
    if yt is not None:a.set_yticks(yt)
    if xl is not None:a.set_xlim(*xl)
    if yl is not None:a.set_ylim(*yl)
    return a
def colorbar(f,m,x,y,w,h,label='',ticks=None,vertical=False):
    cc=f.colorbar(m,cax=ax(f,x,y,w,h),orientation='vertical' if vertical else 'horizontal',ticks=ticks)
    cc.outline.set_visible(False);cc.ax.tick_params(length=1.8,pad=1.8,labelsize=6.8)
    cc.solids.set_edgecolor('face')
    if label:cc.set_label(label,fontsize=7.2,labelpad=2)
    return cc
def legend(a,where='best',**kw):
    return a.legend(loc=where,**kw)
def dotkey(c,s='o',name='',ms=4,edge='white'):
    return Line2D([],[],color=c,lw=0,marker=s,ms=ms,mec=edge,mew=.4,label=name)
def linekey(c,name='',ls='-',lw=1.5):
    return Line2D([],[],color=c,lw=lw,ls=ls,label=name)
def note(a,x,y,label,**kw):
    return a.text(x,y,label,**({'transform':a.transAxes,'va':'center','ha':'left','fontsize':7.1}|kw))
def caxis(a,labels):
    a.set_xticks(range(len(labels)),labels)
    a.tick_params(axis='x',length=0,pad=4)
def axislog(a,axis='y'):
    from matplotlib.ticker import NullLocator,NullFormatter
    (a.set_yscale if axis=='y' else a.set_xscale)('log')
    o=a.yaxis if axis=='y' else a.xaxis
    o.set_minor_locator(NullLocator());o.set_minor_formatter(NullFormatter())
    o.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:g}'))
def band(a):
    for x,y,c in [(1.4,2,blue),(4.8,5.1,orange)]:
        a.axvspan(x,y,color=c,alpha=.12,lw=0,zorder=0)
def save(f,name):
    f.canvas.draw()
    rend=f.canvas.get_renderer()
    outside=[]
    for t in f.findobj(mpl.text.Text):
        if not t.get_visible() or t.get_text()=='' or t.get_alpha()==0:continue
        b=t.get_window_extent(rend)
        if b.x0 < -0.5 or b.x1>f.bbox.x1+.5 or b.y0<-.5 or b.y1>f.bbox.y1+.5:outside.append((t.get_text(),[round(v,1) for v in b.extents]))
    if outside:raise ValueError(('OUTSIDE',name,outside[:10]))
    f.savefig(F/(name+'.pdf'),dpi=600,metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None,'Title':name})
    f.savefig(F/(name+'.svg'),dpi=600,metadata={'Date':None,'Title':name})
    f.savefig(Q/(name+'.png'),dpi=180)
    plt.close(f)
    print('Rendered',name)
def unit(v):return v/np.linalg.norm(v)
def pts(d):return d[['x_nm','y_nm','z_nm']].to_numpy()
def shade(c,t):return tuple(np.clip(np.array(to_rgb(c))*(1-t)+np.ones(3)*t,0,1))
def trace(a,d,V,origin,chooser,scale=1,smooth=True):
    """Perspective-free, depth-ordered C-alpha trace. Never connect across numbering gaps."""
    rr=d.residue.values;coords=(pts(d)-origin)@V
    part=np.split(np.arange(len(rr)),np.flatnonzero(np.diff(rr)!=1)+1)
    paths=[];cc=[];lw=[];zs=[]
    for ids in part:
        if len(ids)<2:continue
        u=rr[ids];xyz=coords[ids]
        z=np.linspace(u[0],u[-1],(len(u)-1)*(4 if smooth else 1)+1)
        xx=CubicSpline(u,xyz,axis=0)(z)
        for r,p,q in zip((z[:-1]+z[1:])/2,xx,xx[1:]):
            c,w,prio=chooser(r)
            paths.append([p[:2],q[:2]]);cc.append(c);lw.append(w*scale);zs.append((p[2]+q[2])*.5+prio)
    order=np.argsort(zs)
    lines=np.array(paths)[order];z=np.array(zs)[order]
    c=[shade(cc[i],.15*(1-.5*np.tanh(z[j]))) for j,i in enumerate(order)]
    a.add_collection(LineCollection(lines,colors=c,linewidths=np.array(lw)[order],capstyle='round',joinstyle='round',zorder=2))
    a.set_aspect('equal',adjustable='box');a.axis('off')
    return {r:p for r,p in zip(rr,coords)}
def bar(a,x,y,length,label,dy=.12):
    a.plot([x,x+length],[y,y],lw=1,color=ink,solid_capstyle='butt',clip_on=False)
    a.text(x+length/2,y+dy,label,ha='center',va='bottom',size=6.7)


# Lettering and callouts share physical sizes across all panels.
def tag(a,pt,xy,label,c=gray,ha='left',size=6.6,bold=False,back=False,**kw):
    """A leader with its tip on the data. Coordinates use the scales of a."""
    cfg=dict(ha=ha,va='center',fontsize=size,color=ink,zorder=10,
             weight='bold' if bold else 'normal',
             arrowprops=dict(arrowstyle='-',color=c,lw=.65,shrinkA=1.8,shrinkB=2.3))
    if back:cfg['bbox']=dict(fc='white',ec='none',alpha=.91,pad=.7)
    return a.annotate(label,xy,pt,**(cfg|kw))
def point(a,x,y,i,ms=4.5,c=None,open_marker=False,**kw):
    col=colors[i] if c is None else c
    return a.plot(x,y,**(dict(marker=sty[i],ls='none',ms=ms,color=col,zorder=6,
                 mfc='white' if open_marker else col,mec=col if open_marker else 'white',
                 mew=.85 if open_marker else .48)|kw))
def inset(parent,bounds):
    """Inset rect in parent axes fractions, with a white background and fine axes."""
    a=parent.inset_axes(bounds,zorder=12)
    a.tick_params(axis='both',labelsize=6.05,pad=1.5,length=1.7,width=.45)
    for s in a.spines.values():s.set_linewidth(.45)
    return a
def guide(a,key,value,col=gray):
    return (a.axhline if key=='y' else a.axvline)(value,c=col,lw=.57,ls=(0,(2,2.25)),zorder=.6)
def keyrow(f,x,y,handles,fs=6.55,spacing=1.6):
    return f.legend(handles=handles,loc='center',ncol=len(handles),fontsize=fs,
                    bbox_to_anchor=(x/f.mm[0],1-y/f.mm[1]),columnspacing=spacing)
def halos(line,width=2.25):
    line.set_path_effects([pe.Stroke(linewidth=width,foreground='white'),pe.Normal()])
    return line
