# -*- coding: utf-8 -*-
"""Render a separate Chinese editorial assessment. No changes to the article."""
from pathlib import Path
import os,math,re,json
import numpy as np
import pandas as pd
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
R=Path(__file__).resolve().parent
OUT=R/'output'/'pdf'; OUT.mkdir(parents=True,exist_ok=True)
C=R/'results'
P=OUT/'GPR126_R1_review_ZH.pdf'
fonts={'cn':'msyh.ttc','cb':'msyhbd.ttc','r':'arial.ttf','b':'arialbd.ttf','m':'cambria.ttc','i':'cambriai.ttf'}
for name,f in fonts.items():
    p=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'/f
    pdfmetrics.registerFont(TTFont(name,str(p),subfontIndex=0))
W,H=A4; X=39; L=W-2*X
navy='#142F4A';ink='#203448';muted='#496176';teal='#006D68';red='#A5472A';blue='#275E99'
mint='#EAF5F3';rose='#FCF1E9';pale='#F2F6FA';hair='#CDD9E3';purple='#724E97'
c=canvas.Canvas(str(P),pagesize=A4,pageCompression=1,invariant=1)
c.setTitle('GPR126 | R1 力学响应与脉冲检出能力审阅')
c.setAuthor('GPR126 项目 · 作者审阅材料')
missing=set()
def colour(x):return HexColor(x)
def line(x,y,z,h,col=hair,w=.6,dashed=False):
    c.saveState();c.setLineWidth(w);c.setStrokeColor(colour(col))
    if dashed:c.setDash(3,2)
    c.line(x,H-y,z,H-h);c.restoreState()
def box(x,y,w,h,col):
    c.setFillColor(colour(col));c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def circle(x,y,r,col):
    c.setFillColor(colour(col));c.circle(x,H-y,r,stroke=0,fill=1)
def font(ch,mode):
    if mode in ['i','m']:k=mode
    elif ord(ch)<128:k='b' if mode in ['b','cb'] else 'r'
    else:k='cb' if mode in ['cb','b'] else 'cn'
    for f in (k,'m','cn','r'):
        if ord(ch) in pdfmetrics.getFont(f).face.charToGlyph:return f
    missing.add(ch);return k
def ws(s,n=10,mode='cn'):
    return sum(pdfmetrics.stringWidth(ch,font(ch,mode),n) for ch in s)
def txt(x,y,s,n=10,col=ink,mode='cn',align='l',limit=None):
    s=str(s);a=ws(s,n,mode)
    if limit and a>limit+.2:raise ValueError(('too long',s,a,limit))
    if align=='r':x-=a
    if align=='c':x-=a/2
    if x<8 or x+a>W-8:raise ValueError(('edge overflow',s,x,a))
    c.setFillColor(colour(col))
    run='';old=''
    for ch in s+' ':
        k=font(ch,mode)
        if k!=old and run:
            c.setFont(old,n);c.drawString(x,H-y,run);x+=pdfmetrics.stringWidth(run,old,n);run=''
        run+=ch;old=k
    if run:c.setFont(old,n);c.drawString(x,H-y,run)
def split(s,w,n,mode):
    tokens=re.findall(r'[A-Za-z0-9]+(?:[\/_\-\.][A-Za-z0-9]+)*|.',s)
    arr=[];st=''
    for t in tokens:
        if ws(st+t,n,mode)>w-2 and st:
            if t in '，。、！）》；：？.,%”】）' or st[-1] in '（《【“':
                if len(st)>=2:
                    last=re.search(r'[a-zA-Z0-9]+(?:[./–-][a-zA-Z0-9]+)*$',st)
                    take=len(last.group()) if last and len(last.group())<len(st) else 1
                    arr.append(st[:-take].rstrip());st=st[-take:]
                else:arr.append(st);st=''
            else:arr.append(st.rstrip());st=''
        st+=t if st or t!=' ' else ''
    if st:arr.append(st.rstrip())
    return arr
def par(y,s,x=X,w=L,n=10.4,lh=16.5,col=ink,mode='cn',maxlines=None):
    arr=split(s,w,n,mode)
    if maxlines and len(arr)>maxlines:raise ValueError((len(arr),maxlines,s))
    for i,t in enumerate(arr):txt(x,y+i*lh,t,n,col,mode)
    return y+len(arr)*lh
def head(y,s):
    txt(X,y,s,13.3,navy,'cb');return y+21
def note(y,tag,s,bg=mint,clr=teal):
    arr=split(s,L-28,10.1,'cn');h=38+len(arr)*15.4
    box(X,y,L,h,bg);box(X,y,2.3,h,clr)
    txt(X+13,y+17,tag,10.5,clr,'cb')
    par(y+35,s,X+13,L-28,10.1,15.4)
    return y+h+17
def row(y,widths,labels,bg=None,bold=False,n=9.55,lh=14.1,pad=6,firstcol=navy):
    widths=[L*t/sum(widths) for t in widths]
    lines=[split(t,w-2*pad,n,'cb' if bold or j==0 else 'cn') for j,(w,t) in enumerate(zip(widths,labels))]
    h=max(map(len,lines))*lh+9
    if bg:box(X,y,L,h,bg)
    x=X
    for j,(w,ls) in enumerate(zip(widths,lines)):
        for k,s in enumerate(ls):txt(x+pad,y+14.4+lh*k,s,n,navy if bold else firstcol if j==0 else ink,'cb' if bold or j==0 else 'cn',limit=w-2*pad+3)
        x+=w
    line(X,y+h,X+L,y+h)
    return y+h
def table(y,widths,labels,rows,n=9.55,lh=14.1):
    delta=0.
    n+=delta;lh+=delta*1.6
    y=row(y,widths,labels,pale,True,n,lh)
    for i,labels in enumerate(rows):y=row(y,widths,labels,None,False,n,lh)
    return y+20
def page(num,tab,title,deck):
    global pnum
    pnum=num
    txt(X,36,'GPR126    /    BIOPHYSICS',9.3,teal,'b')
    txt(X+L,36,'R1 审阅与复算     ·     '+tab,9.1,muted,'cn','r')
    line(X,46,W-X,46,navy,1.1)
    txt(X,80,title,21.2,navy,'cb',limit=L)
    txt(X,101,deck,10.3,muted,limit=L)
    line(X,H-40,W-X,H-40)
    txt(X,H-24,'2026.12.21     /     Communications Physics     ·     作者内部审阅',8.8,muted)
    txt(W-X,H-24,'%02d    /    06'%num,9.4,teal,'b','r')
    c.bookmarkPage('pg'+str(num));c.addOutlineEntry(title,'pg'+str(num),level=0)
    return 126
def end(y):
    print('Page',pnum,'bottom approx.',round(y,1))
    if y>802:raise ValueError('body overflow on '+str(pnum))
    c.showPage()
def equation(y,s):
    box(X,y-15,L,25,pale)
    txt(X+L/2,y+1,s,12.4,navy,'m','c',L-14)
    return y+29
def axis(x,y,w,h,xlim,ylim,xt,yt,header,xlab,xf=str,yf=str):
    l=x+30;t=y+20;r=x+w-10;b=y+h-30
    xp=lambda a:l+(r-l)*(a-xlim[0])/(xlim[1]-xlim[0])
    yp=lambda a:b-(b-t)*(a-ylim[0])/(ylim[1]-ylim[0])
    txt(x,y+7,header,9.5,navy,'cb',limit=w)
    for v in yt:
        line(l,yp(v),r,yp(v),'#DCE5ED',.45)
        txt(l-5,yp(v)+2.7,yf(v),8.1,muted,'r','r')
    line(l,t,l,b,muted,.62);line(l,b,r,b,muted,.62)
    for v in xt:
        line(xp(v),b,xp(v),b+3,muted,.6);txt(xp(v),b+12,xf(v),8,muted,'r','c')
    txt((r+l)/2,b+26,xlab,8.65,muted,'cn','c')
    def curve(xs,ys,col,width=1.6,dash=None,points=False):
        c.saveState();c.setLineWidth(width);c.setStrokeColor(colour(col))
        if dash:c.setDash(dash)
        c.setLineJoin(1);path=c.beginPath()
        for i,(v,u) in enumerate(zip(xs,ys)):
            if i==0:path.moveTo(xp(v),H-yp(u))
            else:path.lineTo(xp(v),H-yp(u))
        c.drawPath(path);c.restoreState()
        if points:
            for v,u in zip(xs,ys):circle(xp(v),yp(u),1.9,col)
    return xp,yp,curve
def legend(y,items):
    dx=X
    for s,cl,dash in items:
        line(dx,y-3,dx+14,y-3,cl,1.7,dash);txt(dx+19,y,s,8.9,muted)
        dx+=ws(s,8.9)+36
    if dx-16>X+L:raise ValueError('legend too long')
    return y+18

def readtab(s):
    return pd.read_csv(C/(s+'.csv'),keep_default_na=False)
holds=readtab("01_hold_response")
probes=readtab("02_pulse_areas")
noise=readtab("03_noise_curves")
bounds=readtab("06_probe_bound")
grid=readtab("08_gain_baseline")
limits=readtab("09_feasible_ranges")
curves=readtab("10_hold_curves")
designs=readtab("12_design_comparison")
sens=readtab("14_profile_sensitivity")
def fetch(data,**kw):
    r=data
    for k,v in kw.items():r=r[r[k]==v]
    if len(r)!=1:raise ValueError((kw,len(r)))
    return r.iloc[0]
def pc(n):return '≈100%' if n>.99995 else f'{100*n:.2f}%'
def fn(z):return ('%.3f'%z).rstrip('0').rstrip('.')
def source(y,t):
    return par(y,t,n=8.9,lh=13.8,col=muted)
def pair_canvas(y,h,xt,yt,limx,limy,heads,label,fmt=str):
    return [axis(X+i*(L/2+10),y,L/2-10,h,limx,limy,xt,yt,title,label,xf=fmt)
            for i,title in enumerate(heads)]
labels=['Bell 算例','受约束组','零信号']
models=['Bell','PMF_upper_tail','null']
styles=[(.5,blue),(1.,teal),(2.,red)]
y=page(1,'审阅结论','动力学能改变响应时间，信号有多大？',
       'GPR126 受体力学模型   /   Communications Physics 拟投稿稿   /   2026 年 12 月 18 日 R1')
y=note(y-5,'建议保留七张主图，优先改图 5 至图 7 的比较方式',
       '图 4 已算出在一组结构约束下，20 pN 的稳态增量上限为 0.209 nM。读者接下来会问，达不到 1 nM 时，改变 SEA 动力学还能留下哪些信息？建议沿用同一对模型，依次比较绝对幅度、半响应时间和脉冲检出率。')
y=head(y+4,'三项结果决定论文应当怎样写')
y=table(y-6,[113,201,203],['问题','复算结果','写作取舍'],[
['能否缩短等待？','两条速率增至四倍。10 pN 下达到 1 nM 需时从 18.59 s 降至 10.29 s。','作为摘要的设计结果。同时说明稳态阈值保持在 7.406 pN，有限时长下的力阈值随速度改变。'],
['同样快就同样强吗？','10 pN 下半响应均需 18.87 s。两个平台分别为 3.165 和 0.0592 nM。','图 5 把时间与平台配对。相同的半响应时间来自模型构造，不能用来证实天然 SEA 的速率。'],
['能估准弛豫时间吗？','15/30 s 探测时，落入目标时间 ±20% 的比例为 61.68% 和 2.95%。纯噪声偶然落入同一区间的比例为 2.90%。','图 7 分别画检出概率与估计准确率。给出单条完整面积的假设噪声 1 nM·s，在同一坐标上标出零信号对照。']],9.8,14.8)
y=head(y+3,'按读者遇到问题的顺序修改')
y=table(y-5,[110,407],['R1 位置','具体处理'],[
['摘要、图 1','开篇问能否在保持稳态力阈值的同时缩短等待时间。用 10 pN、30 s 的同条件读数连接设计与结构约束。'],
['图 2 至图 4','保留结构与能量两条证据。图 4a–d 的 2.11 倍源于 38.53 pN 下排除中间构象后的分区比较。图 4e、f 再回到受体力区间。'],
['图 5、图 6','保留独立改变速率比和速率和的对照。对分段 Bell 算例，用各自的弛豫时间复算受约束响应，见第 2 页。'],
['图 7、补充说明 9','保留原脉冲与非线性反例。在结尾给出预先指定的一次探测能达到的检出上限，推导移入补充材料。'],
['补充说明 8','集中给出基线与增益的敏感性，交代哪一项假设改变后有机会达到 1 nM，见第 5 页。']],9.65,14.4)
y=note(y+2,'对送审风险的判断','R1 已有动力学对照、噪声模拟与饱和反例。最值得改的是把图 4 的条件带到脉冲预测中。若把理论响应写成天然 SEA 的定量能力，未定标的受力几何、速率和增益会直接影响结论。',pale,navy)
y=par(y+1,'本轮为作者内部审阅。沿用 R1 的零力平衡起点、相对基线的 cAMP 增量与单受体 0–20 pN 理论区间。所有新增概率均来自指定噪声模型。分子模拟的受力范围沿用原协议。',n=9.75,lh=15.4,col=muted)
end(y)

y=page(2,'图 5 与图 6','把响应变快和信号变强分开看',
       '同一受体张力 10 pN，零力平衡起步。左图与右图的纵轴量程不同，时间轴相同。')
y=par(y,'Bell 算例给定两条假设速率。受约束组在给定平均力势（PMF）、受力几何与基线下，选出最能随力增加占有率的那组高伸长构象，记其占有率为 U。两组共用弛豫时间函数。基线取 1/501，增益取 10 nM。')
y=legend(y+5,[('两条速率均为基准的 0.5 倍',blue,False),('基准速率',teal,False),('两条速率均为基准的 2 倍',red,False)])
def hold_chart(x,y,yrange,yt,title,col):
    xp,yp,curve=axis(x,y,L/2-10,156,[0,90],[0,yrange],[0,15,30,45,60,75,90],yt,title,'恒力加载时间（s）')
    if col=='Bell_nM':
        line(xp(0),yp(1.),xp(90),yp(1.),muted,.9,True)
        txt(xp(88),yp(1.)-4,'1 nM',8.2,muted,'r','r')
    for s,color in styles:
        r=curves[curves.speed==s]
        curve(r.t_s,r[col],color,1.6)
        md='Bell' if col=='Bell_nM' else 'PMF_upper_tail'
        h=fetch(holds,model=md,speed=s,f_pN=10.)
        circle(xp(h.t_half_s),yp(h.c_plateau_nM/2),2.6,color)
hold_chart(X,y,3.4,[0,1,2,3],'A    Bell 算例   /   ΔcAMP（nM）','Bell_nM')
hold_chart(X+L/2+10,y,.064,[0,.02,.04,.06],'B    受约束组   /   ΔcAMP（nM）','PMF_upper_tail_nM')
y=source(y+171,'圆点为达到各自平台一半的时刻。相同速率倍率下，Bell 算例的增量约为受约束组的 53 倍。归一化后曲线重合。')
rows=[]
for s,col in styles:
    b,u=[fetch(holds,model=key,speed=s,f_pN=10.) for key in models[:2]]
    rows.append([fn(s)+' 倍',f'{b.molecular_tau_s:.2f}',f'{b.t_half_s:.2f}',f'{b.c_at30s_nM:.3f}',
                 f'{u.c_at30s_nM:.4f}',f'{float(b.t_to_1nM_s):.2f} / 达不到'])
y=table(y+2,[60,71,84,90,96,116],['速率倍率','分子 τ (s)','半响应 (s)','Bell 30 s (nM)','受约束 30 s (nM)','至 1 nM (s)，两组'],rows,9.15,14.2)
y=par(y+1,'在相同的速率倍率下，响应等于平台乘以同一个归一化时间函数 H。H 还包含受体、G 蛋白、腺苷酸环化酶及 cAMP 周转的延迟。分子弛豫时间缩短四倍，达到 1 nM 所需时间约缩短 45%。',n=10.05,lh=15.4)
y=head(y+6,'图 6 可补一个对照，隔离分段斜率改变的时间效应')
rows=[]
for a in [.6,0.,-.6]:
    r=fetch(designs,family='eps',setting=a,target_nM=1.)
    rows.append([f'{a:+.1f}' if a else '0',f'{r.tau_10_s:.2f}',f'{r.half_plateau_s:.2f}',f'{r.c_10pN_30s_nM:.4f}',f'{r.tail_with_same_tau_10pN_30s_nM:.4f}'])
y=table(y-4,[76,82,94,133,132],['斜率参数 ε','分子 τ (s)','半响应 (s)','原模型 30 s (nM)','受约束 30 s (nM)'],rows,9.45,14.1)
y=par(y,'三个分段模型同时改变平台和弛豫。将平台统一为 0.0592 nM，保留各自的 τ 后，30 s 响应仍按原次序排列，最大与最小之比从 19.7 降至 1.34。建议在图 6 结果段报告这组对照，原等值线保留。',n=10.05,lh=15.5)
y=note(y+3,'读图时还要保留力阈值','把速率比的对数斜率从参考值的 0.9 倍改到 1.1 倍，固定速率和，Bell 设计的稳态阈值由 8.23 变到 6.73 pN。若采用同一个 U 并保留相同速率和，三个设计便给出同一条响应曲线。',pale,navy)
y=source(y+3,'数据见结果表 01、10、12、13。受约束列采用同一 U 和对应的 τ 重建速率，原分段正向速率随之改变。')
end(y)

y=page(3,'图 7 与补充说明 9','能检出脉冲差异，能否估准弛豫时间？',
       '交换两段刺激的次序，再按同样的方式加上探测段。分别检验次序效应、探测增量与时间估计。')
y=par(y,'交换 6 pN 持续 60 s 和 12 pN 持续 20 s 的次序。将增量 cAMP 积分至完全恢复，取先低后高减先高后低，得面积差 D(0)。两序列末尾都加上时长 t 的 10 pN 探测，记面积差为 D(t)。')
y=equation(y+2,'J(t) = D(t) − D(0)')
rows=[]
for g,label in zip(models,labels):
    r=fetch(noise,model=g,speed=1.,t_s=15.,sd_area_nM_s=1.)
    rows.append([label,*[f'{v:.3f}' if v else '0' for v in [r.D0_nM_s,r.Jt_nM_s,r.J2t_nM_s]],
                 pc(r.reject_D0),pc(r.reject_Jt),pc(r.ratio_valid),pc(r.in_target_unconditional)])
y=table(y-3,[78,59,55,55,67,66,68,69],['情形','D(0)','J(15)','J(30)','检出 D(0)','检出 J(15)','比值有效','落入目标'],rows,9.25,14.6)
y=source(y-3,'面积单位均为 nM·s。各检验单独预先指定，已知单条面积误差标准差 σA = 1 nM·s，双侧显著性水平 5%。零信号行的“检出”表示假阳性。目标为 10.0715 s 的 ±20%，所有试次均计入分母。')
y=legend(y+4,[('Bell 算例',blue,False),('受约束组',teal,False),('零信号对照',red,True),('灰线为 σA = 1 nM·s',muted,True)])
panels=pair_canvas(y,172,[-3,-2,-1,0,1],[0,25,50,75,100],[-3,1],[0,103],
        ['A    检出 J(15) 的概率（%）','B    15/30 s 估计落入目标的概率（%）'],
        '单条面积误差标准差（nM·s，对数轴）',lambda v:fn(10.**v))
for (xp,yp,curve),field in zip(panels,['reject_Jt','in_target_unconditional']):
    line(xp(0),yp(0),xp(0),yp(100),muted,.7,True)
    for g,col,dash in zip(models,[blue,teal,red],[None,None,[3,2]]):
        q=noise[(noise.model==g)&(noise.speed==1)&(noise.t_s==15)].sort_values('sd_area_nM_s')
        curve(np.log10(q.sd_area_nM_s),100*q[field],col,1.65 if g!='null' else 1.05,dash)
        if g!='null':
            dot=q[q.sd_area_nM_s==1.]
            circle(xp(0),yp(100*float(dot[field].iloc[0])),2.2,col)
y+=194
y=head(y,'比值落在合法区间，并不保证估计准确')
y=par(y,'若 J(t) 为非零单指数响应，R = J(2t) / J(t) = 1 + exp(−t/τ)。当 1 < R < 2 时可反解正的 τ。探测共用无探测时的两条曲线，两个 J 的误差相关系数为 0.5。即使真实对比量为零，仍有 1/6 的噪声比值落在合法区间。',n=10.1,lh=15.6)
y=note(y+2,'建议用这组数字收束图 7i',
       '受约束组的 J(15) 检出率为 5.24%，接近 5% 假阳性率。2.95% 的估计落入目标，零信号也有 2.90%。若要求先检出 J(15) 且时间落入目标，二者分别为 0.128% 和 0.113%。零信号本身没有可恢复的弛豫时间。')
y=par(y+1,'将假设噪声降到 0.05 nM·s，受约束组已有 82.75% 的试次能检出 J(15)，但只有 13.69% 的时间估计落入目标。这个例子把两种任务区分得更清楚，建议在补充图 S9 的图注中保留。',n=10.2,lh=16.1)
y=source(y+4,'结果表 02–05。R1 的 20 万次抽样给出 Bell 组 61.69%，高精度积分为 61.68%。两种方法使用相同协方差与判据。')
end(y)

y=page(4,'图 7 结尾建议','换探测力能提高多少检出率？',
       '本轮新增的条件上限。每次预先指定一个 J，用四条独立的完整面积构成，未合并重复测量。')
y=par(y,'保留 0–20 pN 受体力区间、共同受力几何、原 PMF 网格、基线 1/501、增益 10 nM 及参考弛豫时间。每条完整面积加独立高斯误差，σA = 1 nM·s。先看原协议，再分两步放宽约束。')
b15=fetch(bounds,grid_subdivisions=1,speed=1.,probe_s=15.)
binf=fetch(bounds,grid_subdivisions=1,speed=1.,probe_s=np.inf)
r15=fetch(noise,model=models[1],t_s=15.,speed=1.,sd_area_nM_s=1.)
rows=[
['原协议','前两段和探测均固定，10 pN 探测 15 s',f'{r15.Jt_nM_s:.4f}',pc(r15.reject_Jt)],
['只换探测力','前两段固定，第三段仍为 15 s',f'{b15.max_J_probe_only_nM_s:.4f}',pc(b15.max_power_probe_only)],
['放宽探测段','前两段固定，探测力和时长均可变',f'{binf.max_J_probe_only_nM_s:.4f}',pc(binf.max_power_probe_only)],
['放宽前两段','三段力和前两段时长均可变，探测 15 s',f'{b15.J_abs_sup_nM_s:.4f}',pc(b15.sup_power_at_unit_sd)],
['全部放宽','三段力和时长均可变，不限总受力积分',f'{binf.J_abs_sup_nM_s:.4f}',pc(binf.sup_power_at_unit_sd)]]
y=table(y,[93,238,109,77],['受约束组','允许改变的条件','|J|（nM·s）','检出率'],rows,9.7,14.3)
y=source(y-3,'第一行是原协议的模型值，后四行列出相应条件下的上限。保留前两段指两种次序都保持原来的 600 pN·s，探测另计。')
y=head(y+7,'为什么存在上限')
y=equation(y+2,'|J(t)| = G  h₁ h₂  |p₂ − p₁|  |τ₃ − τ₀|  [1 − exp(−t/τ₃)]')
y=par(y,'每段接近平台的比例 h 都不超过 1。对这张能量表，任意固定状态在两种受力下的占有率差绝对值不超过 0.02093。所用弛豫时间在 10.393 pN 处达到 10.124 s，与零力值最多相差 8.128 s。将占有率差和时间差的上界相乘，再乘以 10 nM 增益，得到 1.701 nM·s 的上确界。',n=10.1,lh=15.6)
y=par(y+2,'逼近这个数值需要允许一段零力等待，另一段取 20 pN，并把各段时间放得足够长。实际图 7 的两段正力脉冲受更严格的限制。探测过长时，J(2t)/J(t) 趋近于 1，反解时间反而更不稳定。',n=10.1,lh=15.6)
y=head(y+6,'速率和网格的影响')
rows=[]
for sub,s in [(1.,.5),(1.,1.),(1.,2.),(64.,1.)]:
    b=fetch(bounds,grid_subdivisions=sub,speed=s,probe_s=np.inf)
    rows.append(['原网格' if sub==1 else '各区间细分 64 份',fn(s)+' 倍',f'{b.J_abs_sup_nM_s:.3f}',pc(b.sup_power_at_unit_sd),f'{b.necessary_sd_for_80pct_nM_s:.3f}'])
y=table(y-4,[101,75,101,86,154],['积分网格','速率倍率','|J| 上限 (nM·s)','检出率上限','80% 检出所需 σA 上限 (nM·s)'],rows,9.3,14.)
y=par(y,'双侧 5% 检验要达到 80% 检出率，须有 |J| ≥ 5.603 σA。若仍使用原 15 s 探测，所需 σA 最多约为 0.0518 nM·s。若希望 15/30 s 比值有 80% 落入目标范围，σA 还需降至约 0.00669 nM·s。',n=9.95,lh=15.3)
y=note(y+5,'固定原来的总时长和受力积分，仍可接近 15 s 上限','改用 1 pN 约 52.63 s 和 20 pN 约 27.37 s，合计 80 s、600 pN·s。探测力和时长固定在 10 pN 和 15 s。此时 J 为 1.288 nM·s，相当于该时长理论上限的 98%，检出率升至 9.87%。',pale,navy)
y=source(y+4,'结果表 04、06、07、14–16。上限针对预设的单次 J 检验，并假设面积噪声不随时长改变。推导及适用范围见复算说明。')
end(y)

y=page(5,'补充说明 8','哪些基线和增益允许达到 1 nM？',
       '建议把这组敏感性分析放进补充材料，正文图 4 保持现有版面。')
y=par(y,'给定零力占有率 p₀，按零力分布从伸长最大的构象开始选取，直到总概率达到 p₀。这个固定状态在受拉时具有最大的占有率。扫描 p₀ 时允许重新选取状态，每条曲线给出达到 1 nM 所需的最低模型增益。')
y=legend(y+4,[('10 pN，稳态',blue,False),('20 pN，稳态',teal,False),('20 pN，30 s',red,True),('灰色参考线为增益 10 nM',muted,True)])
xp,yp,curve=axis(X,y,L,185,[-2,2],[0,4.15],[-2,-1,0,1,2],[0,1,2,3,4],
                  '允许达到目标的增益范围位于对应曲线上方','零力基线占有率（%，对数轴）',
                  xf=lambda i:fn(10.**i),yf=lambda i:str(10**i))
line(xp(-2),yp(1),xp(2),yp(1),muted,.7,True)
x0=np.log10(100/501)
line(xp(x0),yp(0),xp(x0),yp(4.1),muted,.75,True)
for f,t,col,ds in [(10.,np.inf,blue,None),(20.,np.inf,teal,None),(20.,30.,red,[4,2])]:
    r=grid[(grid.grid_subdivisions==1)&(grid.f_pN==f)&(grid.duration_s==t)].sort_values("baseline")
    xxs=np.log10(100*r.baseline.to_numpy());yys=np.log10(r.gain_for_1nM_nM.to_numpy())
    assert yys.min()>=0 and yys.max()<4.15
    curve(xxs,yys,col,1.55,ds)
    circle(xp(x0),yp(np.log10(fetch(limits,grid_subdivisions=1,f_pN=f,duration_s=t).gain_for_1nM_at_ref_nM)),2.4,col)
txt(xp(x0)+5,yp(3.79),'基线 1/501 ≈ 0.200%',8.9,muted,'cb')
txt(xp(2)-4,yp(3.79),'纵轴为最低增益（nM，对数轴）',8.9,navy,'cb','r')
y+=199
rows=[]
for f,t in [(10.,30.),(10.,np.inf),(20.,30.),(20.,np.inf)]:
    r=fetch(limits,grid_subdivisions=1,f_pN=f,duration_s=t)
    rows.append([f'{f:.0f} pN，'+('稳态' if np.isinf(t) else '30 s'),f'{r.c_at_ref_nM:.4f}',f'{r.gain_for_1nM_at_ref_nM:.2f}',
        f'{100*r.pmin_at_G10:.2f}% – {100*r.pmax_at_G10:.2f}%'])
y=table(y,[91,132,140,154],['条件','原参数上限 (nM)','原基线所需增益 (nM)','增益 10 nM 时可行的基线'],rows,9.4,14.2)
y=par(y,'原参数取 p₀ = 1/501、增益 10 nM。20 pN 下，将基线固定时至少需要 47.78 nM 增益，才能使最有利状态的稳态增量达到 1 nM。增益固定为 10 nM 时，基线进入约 2.10% 至 89.23% 的区间才有可能达到目标。稳态恰等于阈值时，有限时间内仍达不到。',n=10.0,lh=15.3)
y=head(y+6,'能量表的误差会怎样传到探测结果？')
y=par(y,'沿用 R1 的十种网格、积分边界和能量扰动，原 15 s 探测的 J 为 %.3f 至 %.3f nM·s。放宽全部三段后，检出率上限为 %.1f%% 至 %.1f%%。这些人为扰动检验结论对输入的依赖，无法给出 PMF 的抽样置信区间。'%(sens.J15_nM_s.min(),sens.J15_nM_s.max(),100*sens.sup_power_at_unit_sd.min(),100*sens.sup_power_at_unit_sd.max()),n=10.0,lh=15.3)
y=note(y+2,'保留图 3 的两项检查，限定结构输入能支持的结论',
       '2.00 nm 窗口的均值与回加偏置后的预测相差 56.9 pm。把汇总矩当作精确值时，113 对相邻窗口中有 9 对不满足相容条件。建议把 PMF 用作可替换的结构输入，天然 SEA 动力学仍待独立定标。',pale,navy)
y=source(y,'结果表 08、09、14。窗口差异取自 R1 图 3d、f 和补充说明 4，未重新生成原子轨迹。')
end(y)

def english(y,s,n=10.65,lh=15.3,w=L-26,x=X+13,highlight=pale):
    sentences=[];cur=''
    for word in re.findall(r'\d+(?:\.\d+)? (?:nM s|nM|pN|s)\b[.,]?|\S+',s):
        if ws((cur+' '+word).strip(),n,'r')>w-1:
            sentences.append(cur);cur=''
        cur=(cur+' '+word).strip()
    if cur:sentences.append(cur)
    box(X,y-13,L,lh*len(sentences)+13,highlight)
    for j,a in enumerate(sentences):
        txt(x,y+j*lh+4,a,n,ink,'r',limit=w)
    return y+len(sentences)*lh+19
y=page(6,'建议措辞与核验','让摘要和图 7 回答同一个问题',
       '以下英文供作者取舍。R1 的论文、补充材料、图件与投稿文件均保持原样。')
y=head(y,'摘要建议稿')
en=('Can a receptor respond to shorter force pulses while retaining its steady force threshold? '
    'We separate the effects of a rate ratio and a rate sum in a model linking a reversible transition in the GPR126 SEA domain to cyclic adenosine monophosphate (cAMP) signalling. '
    'In an illustrative Bell model, increasing both transition rates fourfold shortens the wait for a 1 nM cAMP increment at 10 pN from 18.59 to 10.29 s at unchanged equilibrium occupancy. '
    'We derive a bound on the response of any fixed structural population from its extension distribution. '
    'For the tabulated SEA profile, matched loading geometry and assumed baseline, gain and relaxation times, the predicted increment at 10 pN after 30 s is at most 0.0454 nM, compared with 2.426 nM in the Bell model. '
    'Reordered pulses show how signal amplitude limits the accuracy of a relaxation estimate under noise.')
assert len(en.split())<=150
y=english(y+2,en)
y=head(y+5,'图 4 到图 5 的过渡')
y=english(y+2,'We next hold the relaxation law fixed and compare two equilibrium populations. The Bell example sets a design target. The upper tail of the SEA extension distribution gives the largest response compatible with the specified profile and baseline. Comparing their absolute and fractional responses separates amplitude from timing.',highlight=mint)
y=head(y+4,'图 7 结果段结尾')
y=english(y+2,'For the constrained population, the 15 s probe gives an additional area contrast of 0.290 nM s. With independent Gaussian errors of standard deviation 1 nM s per area, a two-sided test at the 5% level detects this contrast in 5.24% of trials. Across all three plateau forces from 0 to 20 pN and all durations, the power of a single prespecified test of J cannot exceed about 13.6% under the same profile, baseline, gain and reference relaxation law.',highlight=mint)
y=head(y+6,'复核记录与下一版的取舍')
y=table(y-5,[110,407],['项目','建议'],[
['保留 R1 对照','保留恒定弛豫、仿射弛豫、双时间分量和饱和读出的对照。5/10 s 拟合后用 15 s 校验，另用 15/30 s 评价噪声。两次计算用途分开。'],
['明确可检验量','把图 7 的“时间”写成 10 pN 下的分子弛豫时间。半响应时间还包含下游延迟。任何单次探测上限都要注明面积噪声与重复次数。'],
['复算范围','核对 201 个力点、27 行设计表、64 组原抽样，另检查 3,240 对力值。复算包内有输入表、程序、误差记录和运行说明。']],9.65,14.4)
y=source(y,'对应 R1 正文式 (1)、(2)、(12)、(17)、(18)，图 1、4–7，补充说明 8–9。基线与增益扫描只建议纳入补充材料。')
end(y)
assert not missing,missing
c.save()
print(len(en.split()),"words. Wrote",P.name)
