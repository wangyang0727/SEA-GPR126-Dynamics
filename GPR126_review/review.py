"""Render an editorial comparison. Only the review PDF is written."""
from pathlib import Path
import math,re,csv,json,sys
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as fonts
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
import numpy as np
import fitz
import matplotlib as mpl
mpl.use('Agg')
from matplotlib.mathtext import math_to_image
from matplotlib.font_manager import FontProperties
from io import BytesIO
import os
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'results'
SRC=ROOT.parent/'Communications_Physics_20261215/source_data'
if not SRC.is_dir(): SRC=ROOT/'snapshot/Communications_Physics_20261215/source_data'
PDF=ROOT/'output/pdf/GPR126_两版审阅与七图取舍.pdf'
PDF.parent.mkdir(exist_ok=True,parents=True)
QA=ROOT/'qa'
QA.mkdir(exist_ok=True)
ft=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'
for nick,ff in (('c','msyh.ttc'),('b','msyhbd.ttc'),('a','arial.ttf'),('ab','arialbd.ttf'),('g','georgia.ttf'),('gb','georgiab.ttf')):
    fonts.registerFont(TTFont(nick,str(ft/ff),subfontIndex=0))
mpl.rcParams.update({'mathtext.fontset':'stix','pdf.fonttype':42,'font.family':'serif'})
W,H=A4; L=41; R=W-L; V=R-L; M=W/2
ink='#122E43'; rich='#14384E'; body='#263F50'; mute='#50697B'; faint='#D7E2E6'; pale='#F2F7F8'; teal='#00756E'; orange='#BF501C'; blue='#2959B2'; purple='#7950A1'; white='#FFFFFF'
pal=[teal,blue,orange]
def rows(f,src=DATA):
    with (src/(f+'.csv')).open(encoding='utf-8-sig',newline='') as h: return list(csv.DictReader(h))
def num(x):
    try:return float(x)
    except ValueError:return float('nan')
checks=json.loads((DATA/'checks.json').read_text(encoding='utf-8'))
ww=rows('windows'); ps=rows('pulse_order'); speed=rows('speed_scan'); qrows=rows('F2_pair_means',SRC)
pm=rows('F3_profile',SRC); secs=rows('F3_paired_secants',SRC); tr=rows('F5_traces',SRC)
wc=rows('window_contours');fs=rows('force_scan');bs=rows('baselines')
def pick(rs,kind,m):
    return [r for r in rs if r['family']==kind and abs(num(r['setting'])-m)<1.e-8]
def sel(k,m,t=1):
    return next(r for r in pick(ww,k,m) if float(r['target_nM'])==t)
def xys(rs,a,b):
    return [(num(z[a]),num(z[b])) for z in rs]
def ff(x,n=2):
    return ('%.*f'%(n,float(x))) if np.isfinite(num(x)) else '不跨越'
def dc(x):return HexColor(x)
def width(s,font='c',z=10):
    return fonts.stringWidth(str(s),font,z)
C=canvas.Canvas(str(QA/'base.pdf'),pagesize=A4,pageCompression=1,invariant=1)
C.setTitle('GPR126 | 两版审阅与七图取舍')
C.setAuthor('Manuscript review 2026-12-18')
C.setSubject('SEA kinetics, force-duration windows and the order of mechanical pulses')
fault=[]; eqs=[];n=0;outline=[]; pos=[]; content=[]
def txt(x,y,s,z=10.4,ft='c',color=body,side='l',maxw=None):
    s=str(s); d=width(s,ft,z)
    if maxw and d>maxw:
        sz=z*maxw/d
        if sz<z*.91:fault.append((n,'width',round(sz,2),s))
        z=sz;d=width(s,ft,z)
    x-={'l':0,'c':.5,'r':1}[side]*d
    if x<19 or x+d>W-19 or y>H-12:fault.append((n,'bounds',round(x,1),round(x+d,1),s))
    for c in s:
        if ord(c) not in fonts.getFont(ft).face.charWidths and c!=' ':fault.append((n,'missing',ft,c))
    C.setFont(ft,z);C.setFillColor(dc(color));C.drawString(x,H-y,s)
    pos.append((n,x,y,d,z,s))
def ln(x,y,x2,y2,color=faint,d=.6,dash=None):
    C.saveState();C.setLineWidth(d);C.setStrokeColor(dc(color))
    if dash:C.setDash(dash)
    C.line(x,H-y,x2,H-y2);C.restoreState()
def box(x,y,w,h,col):
    C.setFillColor(dc(col));C.rect(x,H-y-h,w,h,stroke=0,fill=1)
def dot(x,y,r,col,ring=None,d=.8):
    C.saveState();C.setFillColor(dc(col));C.setLineWidth(d)
    if ring:C.setStrokeColor(dc(ring))
    C.circle(x,H-y,r,stroke=int(bool(ring)),fill=1);C.restoreState()
def wrap(s,w,ft,z):
    parts=re.findall(r"[A-Za-z0-9_.,+%/=()<>·-]+| +|.",s)
    lines=[]; buf=''
    for token in parts:
        if width(buf+token,ft,z)>w and buf:
            if token[0] in '，。、！？】）》”」）.。':buf+=token;token=''
            elif buf[-1] in '（“《【‘': token=buf[-1]+token;buf=buf[:-1]
            lines.append(buf.strip());buf=token.lstrip()
        else:buf+=token
    if buf.strip():lines.append(buf.strip())
    return lines
def para(y,s,x=L,w=V,z=10.5,lead=17,ft='c',col=body,until=None):
    lines=wrap(s,w,ft,z)
    for j,t in enumerate(lines):txt(x,y+lead*j,t,z,ft,col)
    if until and y+lead*(len(lines)-1)>until:fault.append((n,'height',y+lead*(len(lines)-1),until,s[:25]))
    return y+lead*len(lines)
def ens(y,s,x=L,w=V,z=11.1,lead=16,ft='g',col=body,until=None):
    cur=''; lines=[]
    for word in re.findall(r"\b[0-9]+(?:[.][0-9]+)? (?:pN|nM|s)\b[.,]?|\S+",s):
        if width(cur+' '+word,ft,z)>w:
            lines.append(cur);cur=word
        else:cur=(cur+' '+word).lstrip()
    if cur:lines.append(cur)
    for i,t in enumerate(lines):txt(x,y+lead*i,t,z,ft,col)
    if until and y+lead*(len(lines)-1)>until:fault.append((n,'enheight',y+lead*(len(lines)-1),until,s[:25]))
    return y+len(lines)*lead
def eq(y,formula,sz=12,x=M,w=V,col=ink,align='c'):
    st=BytesIO()
    math_to_image('$'+formula+'$',st,prop=FontProperties(size=sz),format='pdf',color=col)
    raw=st.getvalue()
    t=fitz.open(stream=raw,filetype='pdf');fw,fh=t[0].rect.width,t[0].rect.height;t.close()
    sc=min(1.,w/fw); fw*=sc;fh*=sc
    if sc<.85:fault.append((n,'eq',sc,formula))
    if align=='c':x-=fw/2
    eqs.append((n-1,(x,y-fh/2,x+fw,y+fh/2),raw))
def head(kind,title,sub):
    global n
    if n:C.showPage()
    n+=1;outline.append([1,title,n])
    txt(L,32,'GPR126',10.8,'ab',teal)
    txt(L+52,32,'/   SEA   BIOPHYSICS',8.2,'ab',mute)
    txt(R,32,'版本对照审阅     /     '+kind+'     /     2026.12.18',8.3,'c',mute,'r')
    ln(L,43,R,43,ink,.86)
    txt(L,81,title,21.5,'b',ink,maxw=V)
    txt(L,105,sub,10.65,'c',teal,maxw=V)
def foot(ref):
    ln(L,797,R,797,ink,.64)
    txt(L,815,ref,8.05,'c',mute,maxw=V-57)
    txt(R,815,f'{n:02d}   /   10',9,'ab',teal,'r')
def h(y,t,x=L,w=V):
    txt(x,y,t,13.1,'b',ink,maxw=w)
def call(y,t,s,ht=63,z=10.2):
    box(L,y,V,ht,pale);box(L,y,2.5,ht,teal)
    txt(L+12,y+18,t,10.9,'b',teal)
    para(y+36,s,L+12,V-24,z,15.7,until=y+ht-5)
def table(y,ws,hd,rs,rh=24,columns=None,x=L,fs=9.5,high=None,first=True,hh=23):
    ws=np.array(ws,dtype=float);ws*=V/ws.sum()
    if columns is None:columns='l'+'r'*(len(ws)-1)
    def row(iy,tots,top=False,emp=False):
        xx=x
        for j,(val,w) in enumerate(zip(tots,ws)):
            sd=columns[j];left=xx+({'l':7,'r':w-7,'c':w/2}[sd])
            if isinstance(val,tuple):val,cl=val
            else:cl=ink if top else teal if emp else body
            ff='b' if top or emp or (first and j==0) else 'c'
            txt(left,iy,val,fs-.45 if top else fs,ff,cl,sd,w-12)
            xx+=w
    box(x,y,V,hh,'#E5EFF1')
    row(y+hh/2+3.5,hd,True);y+=hh
    for i,r in enumerate(rs):
        if high and i in high:box(x,y,V,rh,'#F0F8F6')
        row(y+rh/2+3.4,r,emp=bool(high and i in high))
        y+=rh;ln(x,y,x+V,y,faint,.5)
    return y
def key(x,y,items,w=V):
    lengths=[width(a,'c',8.6)+21 for a,col in items]
    gap=min(22.,(w-sum(lengths))/(len(lengths)-1)) if len(items)>1 else 0
    if gap<0:fault.append((n,'key',gap))
    for i,(t,cl) in enumerate(items):
        ln(x,y-3,x+13,y-3,cl,1.9,[3,2] if n==8 and i>0 and (t=='先强后弱 HL' or t=='80 s 卸力') else None);txt(x+18,y,t,8.6,'c',body);x+=lengths[i]+gap
class Plot:
    def __init__(self,x,y,w,h,xlim,ylim,xt,yt,xlab,ylab,logx=False,logy=False):
        self.x=x+27;self.y=y+15;self.w=w-35;self.h=h-44
        self.X=lambda a:self.x+self.w*self.frac(a,xlim,logx)
        self.Y=lambda a:self.y+self.h*(1-self.frac(a,ylim,logy))
        self.bot=self.y+self.h;self.right=self.x+self.w
        txt(self.x,y+2,ylab,8.6,'c',mute)
        txt(self.x+self.w/2,y+h,xlab,8.6,'c',mute,'c')
        for t in yt:
            q,l=t if isinstance(t,tuple) else (t,str(t))
            yy=self.Y(q);ln(self.x,yy,self.right,yy,faint,.43)
            txt(self.x-5,yy+2.9,l,8.2,'a',mute,'r')
        for t in xt:
            q,l=t if isinstance(t,tuple) else (t,str(t))
            xx=self.X(q);ln(xx,self.bot,xx,self.bot+3,mute,.55)
            txt(xx,self.bot+12,l,8.2,'a',mute,'c')
        ln(self.x,self.y,self.x,self.bot,mute,.62);ln(self.x,self.bot,self.right,self.bot,mute,.62)
    @staticmethod
    def frac(q,lim,log):
        a,b=lim
        return math.log(q/a)/math.log(b/a) if log else (q-a)/(b-a)
    def line(self,vals,cl=blue,d=1.6,dash=None):
        C.saveState();clip=C.beginPath();clip.rect(self.x,H-self.bot,self.w,self.h);C.clipPath(clip,stroke=0)
        path=C.beginPath();first=True
        for a,b in vals:
            if not np.isfinite(a+b):first=True;continue
            if first:path.moveTo(self.X(a),H-self.Y(b));first=False
            else:path.lineTo(self.X(a),H-self.Y(b))
        C.setLineWidth(d);C.setLineJoin(1);C.setLineCap(1);C.setStrokeColor(dc(cl))
        if dash:C.setDash(dash)
        C.drawPath(path);C.restoreState()
    def mark(self,x,y,cl=teal,r=2.6,ring=white):dot(self.X(x),self.Y(y),r,cl,ring)
    def vt(self,x,c=mute):ln(self.X(x),self.y,self.X(x),self.bot,c,.72,[3,2])
    def hz(self,y,c=mute):ln(self.x,self.Y(y),self.right,self.Y(y),c,.72,[3,2])
    def error(self,x,y,se,c):
        xx=self.X(x);yl=self.Y(y+se);yh=self.Y(y-se)
        ln(xx,yl,xx,yh,c,.8);ln(xx-2.3,yl,xx+2.3,yl,c,.75);ln(xx-2.3,yh,xx+2.3,yh,c,.75)
        self.mark(x,y,c,1.7,None)
def chart_title(x,y,k,t,w=245):
    txt(x,y,k,11.7,'ab',teal);txt(x+18,y,t,10.75,'b',ink,maxw=w-17)
def pathset(p,k,levels,x,y,ds=wc,colors=pal):
    for v,col in zip(levels,colors):p.line(xys(pick(ds,k,v),x,y),col)

# 01. The decision
head('审阅结论','SEA 动力学如何改变受体响应的力和时间范围？','保留 11 月稿的设计问题、12 月稿的结构证据和脉冲检验。把共同的定量预测放在开篇。')
para(143,'11 月稿把“设计 SEA 能改变什么”说得清楚，却把速率比与速率和的区别埋在第 23 页。12 月稿把结构论证做得更扎实，但前四张图都用于结构与能量，信号动力学的主要结果直到第 8 页才出现，力和时间图退到了补充图 6。',until=182)
h(222,'开篇让读者先看两个可以检验的数字')
para(245,'以 cAMP 相对各自零力本底升高 1 nM 为参照。刺激持续 30 秒，受体要承受多大张力？同样施加 10 pN，又要等多久？',until=266)
chart_title(L,296,'A','保持弛豫时间，改变速率比')
chart_title(M+9,296,'B','保持速率比，两条速率同步缩放')
key(L+4,316,[('a = 0.9',teal),('参考',blue),('a = 1.1',orange)],238)
key(M+13,316,[('s = 0.5',teal),('参考',blue),('s = 2',orange)],238)
p=Plot(L,334,244,164,(0,20),(0,10),[0,5,10,15,20],[0,2,4,6,8,10],'受体张力 f (pN)','30 s 时的 ΔcAMP (nM)')
p.hz(1);pathset(p,'ratio',[.9,1,1.1],'force_pN','dC_30s_nM',fs)
for q,cl in zip([.9,1,1.1],pal):p.mark(num(sel('ratio',q)['F_30s_pN']),1,cl,2.5)
p=Plot(M+9,334,244,164,(0,100),(0,3.5),[0,20,40,60,80,100],[0,1,2,3],'恒力持续时间 T (s)','10 pN 下的 ΔcAMP (nM)')
p.hz(1);pathset(p,'speed',[.5,1,2],'time_s','dC_10pN_nM')
for q,cl in zip([.5,1,2],pal):p.mark(num(sel('speed',q)['T_10pN_s']),1,cl,2.5)
txt(L+3,531,'8.78 → 7.08 pN',17,'b',teal)
txt(M+12,531,'18.59 → 10.29 s',17,'b',teal)
para(552,'改变平衡占有率的力敏感性，30 秒所需张力下降。在 10 pN 下，三组 SEA 的弛豫时间都是 10.07 秒。',L+3,239,9.9,15.6,until=590)
para(552,'加快正反两条速率，等待时间缩短。在 10 pN 下，各设计的长时平台都为 3.165 nM。',M+12,239,9.9,15.6,until=590)
call(611,'分子参数可以分开调，读出仍受两者共同影响','这两组理想对照分别改变 SEA 的稳态占有率和分子弛豫时间。观察时间有限时，两者都影响力阈值与等待时间。上述倍率由本轮审阅选取，速率和增益有待实验标定。',68)
h(713,'建议题名')
ens(734,'How SEA kinetics tune the force and duration required for a cAMP response in a GPR126 model',z=12.1,ft='g',col=rich,lead=18,until=758)
foot('11 月稿，第 4、12、23 页   /   12 月稿，第 3-9 页及补充图 6   /   计算定义见本报告第 4 页')
# 02. Manuscript plan
head('主图取舍','七张主图，先给预测，再解释如何检验','图 1 提出问题。图 2 和图 3 限定什么能够从结构推断。图 4 至图 7 连续回答动力学问题。')
txt(L,139,'拟定图序',9.2,'b',mute);txt(L+159,139,'图中应保留的证据，以及进入下一图的理由',9.2,'b',mute)
ln(L,149,R,149,ink,.74)
man=[
('01','受体与预测','11 月图 1 与本轮预测','把施万细胞、GPR126 和 cAMP 放在左侧，右侧放第 1 页两组定量预测。用虚线标出 SEA 到 GAIN 的假设耦合。随后追问，伸长能否告诉我们 SEA 处在哪种状态？'),
('02','SEA 结构','12 月图 1、图 2','保留末端 β 链、受力锚点和实际平均伸长下的配对结果。把 Arg405 与 Asn503 的域内接触和 Tyr551 的跨域环境分开。较长的构象仍可保留更多接触，由此引出能量投影。'),
('03','投影自由能','12 月图 3、图 4','并列 G(ξ)、梯度幅值和短中长区间的权重。说明排除中间区间会怎样改变表观灵敏度。上界推导放入补充材料，正文转向测量双向跃迁率。'),
('04','移动响应力区','11 月图 2、图 3 改算','固定速率和，改变速率比的力依赖。先画稳态占有率，再画 1 nM 等值线和 30 秒截面。用归一化时间曲线重合验证控制条件。'),
('05','改变等待时间','11 月补图 12、12 月图 5','固定速率比，等比例缩放正反速率。沿用同一横纵轴和阈值，突出长时曲线重合、短时曲线分离。把这个对照带到图 7。'),
('06','分段 Bell 检验','11 月图 3、图 4','保留同端点、连续折线的三列图，在相同色标下画力和时间。用一行结果说明单独调整低力段或高力段时的本底效应，其余图放入补充材料。'),
('07','交换脉冲次序','12 月图 5、补充注 6','固定两段的力值与持续时间后交换顺序。积分到恢复，再加相同的第三段。用 5 秒与 10 秒的读出估计弛豫时间，预报 30 秒结果。')]
for i,(k,t,ref,ptext) in enumerate(man):
    y=149+75*i
    txt(L,y+24,k,13.4,'ab',teal if i in (1,2) else blue if i>=3 else ink)
    txt(L+26,y+24,t,10.9,'b',rich)
    txt(L+1,y+45,ref,8.45,'c',mute,maxw=150)
    para(y+18,ptext,L+159,V-161,9.75,15.1,until=y+66)
    ln(L,y+75,R,y+75,faint,.52)
call(697,'从图 3 过渡到图 4 的关键问题是，平衡比例够不够？','即使已经确定两态的平衡比例，也有无穷多对速率能给出这个比例。把两条速率同时加倍，平衡比例不变，弛豫时间减半。由此自然引出两组可分开检验的动力学设计。',69)
foot('图号按建议稿编排。11 月稿指 Newton 版，12 月稿指 Communications Physics 版。原文件与图号保持不变。')
# 03. Structure & energy
head('建议图 2 和图 3','为什么需要两张分子力学图','一张检验伸长能否代表结构，另一张检验能量投影能否给出动力学输入。')
chart_title(L,144,'A','图 2  用实际平均伸长比较结构')
chart_title(M+9,144,'B','图 3  区分局部梯度和区间统计')
key(L+3,165,[('折叠起点 A',teal),('低接触起点 B',orange)],238)
key(M+12,165,[('七点平滑',blue),('区间均值 ± SD',orange)],238)
p=Plot(L,186,245,171,(1.15,5.35),(.15,.7),[1.5,2,3,4,5],[.2,.3,.4,.5,.6,.7],'实际平均投影伸长 (nm)','天然接触比例 Q')
for r in qrows:
    a,b,d,e=[num(r[k]) for k in ('xi_A','Q_A','xi_B','Q_B')]
    p.line([(a,b),(d,e)],'#99ABB4',.72)
for r in qrows:
    for k,col in zip(['A','B'],[teal,orange]):p.mark(num(r['xi_'+k]),num(r['Q_'+k]),col,2.9)
p=Plot(M+9,186,245,171,(.5,10.5),(0,30),[1,3,5,7,9],[0,10,20,30],'投影伸长 ξ (nm)','梯度幅值 (kBT/nm)')
p.line(xys(pm,'xi_nm','smooth_abs_kBT_nm'),blue,1.3)
for r in secs:p.error(num(r['mid_nm']),num(r['boot_abs_mean_kBT_nm']),num(r['boot_abs_sd_kBT_nm']),orange)
para(382,'每条细线连接同一约束中心的两次不同起点模拟。两组中心之间未布置这类配对比较。',L,243,9.1,14.3,col=mute,until=403)
para(382,'点为相邻探针的绝对割线斜率。竖线为 200 次配对重采样的标准差，部分短于符号。',M+9,244,9.1,14.3,col=mute,until=403)
h(436,'图 2 中，拉得更长的 SEA 仍可保留更多天然接触')
para(456,'在 12 个约束中心，每个起点各有一条 60 ns 轨迹。A 相对 B 的天然接触比例和 β 结构比例差值中位数为 0.242 和 0.176。更有力的证据是，5 条长区间 A 的平均伸长比 7 条短区间 B 至少多 2.758 nm，接触比例仍至少高 0.0725。',z=10.15,lead=16.2,until=495)
para(517,'每对的实际平均伸长相差 0.012 至 0.098 nm。正文应写“同一约束中心，不同起始构象”。跨区间的 35 个比较重复使用了这些轨迹，不能按 35 份独立样本检验，也不足以确认两个平衡态。',z=10.15,lead=16.2,until=548)
h(573,'图 3 区分投影自由能、梯度幅值和跃迁率')
para(594,'0.5 到 10.5 nm 之间的投影自由能差为 213.39 kJ/mol。310 K 下，七点平滑后最大梯度幅值为 25.97 kBT/nm。1.5 至 2.0 nm 的绝对割线斜率为 21.25 ± 0.37 kBT/nm。误差棒属于该区间，不能沿用到整条梯度曲线。',z=10.15,lead=16.2,until=633)
para(648,'按 38.53 pN 对自由能曲线重加权后，短、长区间各占 19.6%，中间占 60.8%。排除中间区间后，两端条件概率的斜率是全分布在半占有处斜率上界的 2.11 倍。这个倍数反映区间选择的影响。38.53 pN 是两端等权点，不能当作解折叠力。',z=10.15,lead=16.2,until=683)
call(704,'两张图共同导向一项测量','用一致的受力几何与构象判据，在多个恒力点分别测量折叠态与展开态的驻留时间。受体模型的 0 至 20 pN 是理论应用范围。分子模拟沿用各自的力程和采样支撑区间。',65)
foot('12 月稿，图 1-4 及补充注 1-5   /   配对轨迹、能量剖面和区间重采样均由交付表复核，未重跑 MD')

# 04. Quantitative design
head('建议图 4 和图 5','同一条等值线，分开检验两种动力学设计','横向读出给定时长所需的力，纵向读出给定力下的等待时间。两种读法共享同一套初始条件。')
para(136,'u、v 分别为展开、回折速率。p 为展开概率，P 为其稳态值。下式用 pN 和秒作单位。',z=10.2)
eq(163,r'u=10^{-3}e^{mf},\qquad v=0.5e^{-0.2f},\qquad m=\ln(1000)/20\simeq 0.34539\ {\rm pN}^{-1}',12.9)
eq(194,r'P(f)=\frac{u}{u+v},\qquad \tau(f)=\frac{1}{u+v},\qquad \dot p=\frac{P(f)-p}{\tau(f)},\qquad p(0)=P(0)',12.5)
para(224,'恒力阶跃下，增量 cAMP 等于 10 nM 乘以占有率差 P(f) − P(0)，再乘以单位阶跃响应 H。H 包含 SEA 弛豫和后续的受体、Gs、AC、cAMP 四级响应。后四级分别取 0.5、0.5、1、10 秒，浓度读出位于发光报告器之前。',z=10.2,lead=16.1,until=260)
chart_title(L,294,'A','固定速率和，改变速率比')
chart_title(M+9,294,'B','固定速率比，改变速率和')
eq(318,r'\ln (u_a/v_a)=\ln(0.002)+a(m+0.2)f',11.7,L+123,244)
eq(318,r'(u_s,v_s)=s(u,v),\quad \tau_s=\tau/s',12.0,M+131,244)
key(L+4,344,[('a = 0.9',teal),('1',blue),('1.1',orange)],238)
key(M+13,344,[('s = 0.5',teal),('1',blue),('2',orange)],238)
for x,k,levels in [(L,'ratio',[.9,1,1.1]),(M+9,'speed',[.5,1,2])]:
    p=Plot(x,364,244,165,(5,20),(1,1000),[5,10,15,20],[1,10,100,1000],'受体张力 f (pN)','达到 1 nM 的时间 (s，对数轴)',logy=True)
    p.hz(30);p.vt(10)
    for q,cl in zip(levels,pal):
        ffvals=xys(pick(fs,k,q),'force_pN','T_for_1nM_s')
        extra=[(num(v['F_for_1nM_pN']),num(v['time_s'])) for v in pick(wc,k,q) if v['F_for_1nM_pN']!='not_reached']
        p.line(sorted([v for v in ffvals if math.isfinite(v[1])]+extra),cl)
        p.mark(num(sel(k,q)['F_30s_pN']),30,cl,2.5)
        p.mark(10,num(sel(k,q)['T_10pN_s']),cl,2.5)
txt(L,552,'虚线对应 30 秒和 10 pN。为突出交点，横轴放大至 5 至 20 pN。左侧更小的力均达不到 1 nM。',8.85,'c',mute,maxw=V)
vals=[]
for k,m,l in [('ratio',.9,'a = 0.9'),('ratio',1.,'参考'),('ratio',1.1,'a = 1.1'),('speed',.5,'s = 0.5'),('speed',2.,'s = 2')]:
    rec=sel(k,m)
    vals.append([l,*[ff(rec[f]) for f in ('F_inf_pN','F_30s_pN','T_10pN_s','tau_at_10pN_s','half_plateau_time_10pN_s')]])
table(567,[74,83,82,95,90,96],['设计','长时界 (pN)','30 s 力 (pN)','10 pN 等待 (s)','分子 τ (s)','半平台时间 (s)'],vals,20.1,high=[1],fs=9.35,hh=22)
para(714,'最后三列均取 10 pN。A 组的 τ 均为 10.07 秒，半平台时间均为 18.87 秒，达到 1 nM 的等待时间却不同。B 组的长时力界相同，30 秒力阈值仍有差别。若平台恰为 1 nM，系统只能渐近接近它。',z=10.2,lead=16.1,until=754)
foot('本轮复算，windows.csv 和 force_scan.csv   /   长时界指稳态 ΔcAMP 等于 1 nM 的力，1 nM 为模型参照')
# 05. General case
head('建议图 6','两端速率相同，中间的响应窗口仍能大幅移动','从理想对照回到连续的分段 Bell 关系。采用同一低力起点、同一高力终点和同一条回折曲线。')
para(139,'把两段的连接点固定为 10 pN。ε 为无量纲斜率调整量。正值将更陡的部分放在低力段，负值将它放在高力段。连接点的速率连续，斜率可以变化。',z=10.35,lead=16.2,until=161)
eq(187,r'\ln [u_{\epsilon}(f)/u_0]=m\,[f+\epsilon\min(f,20-f)],\qquad f\in[0,20]\ {\rm pN}',13)
key(L+3,217,[('ε = +0.6   低力段更陡',orange),('ε = 0   单一 Bell',blue),('ε = -0.6   高力段更陡',teal)])
chart_title(L,246,'A','三个设计在两端重合')
chart_title(M+9,246,'B','同为 10 pN，读出随时间分离')
p=Plot(L,267,244,161,(0,20),(.001,1),[0,5,10,15,20],[(.001,'0.001'),(.01,'0.01'),(.1,'0.1'),(1,'1')],'受体张力 f (pN)','展开速率 u (每秒，对数轴)',logy=True)
p.vt(10);pathset(p,'piecewise',[-.6,0,.6],'force_pN','ku_per_s',fs)
p=Plot(M+9,267,244,161,(.1,1000),(0,8.2),[.1,1,10,100,1000],[0,1,3,5,7],'持续时间 T (s，对数轴)','10 pN 下的 ΔcAMP (nM)',logx=True)
p.hz(1);p.vt(30);pathset(p,'piecewise',[-.6,0,.6],'time_s','dC_10pN_nM')
for q,cl in zip([-.6,0,.6],pal):p.mark(30,num(sel('piecewise',q)['dC_10pN_30s_nM']),cl,2.7)
h(465,'把参照从 1 nM 改为 0.5 或 2 nM，排序保持一致')
vals=[]
for q,l in [(.6,'低力段更陡'),(0,'单一 Bell'),(-.6,'高力段更陡')]:
    rec=sel('piecewise',q)
    vals.append([l,*[ff(sel('piecewise',q,t)['F_30s_pN']) for t in (.5,1.,2.)],ff(rec['dC_10pN_30s_nM'],4),ff(rec['T_10pN_s'])])
table(480,[97,74,74,74,102,97],['斜率分配','0.5 nM','1 nM','2 nM','30 s 浓度 (nM)','等到 1 nM (s)'],vals,24,high=[1],fs=9.5)
para(594,'表中第 2 至 4 列为在 30 秒时达到各参照所需的张力，单位为 pN。最后两列取 10 pN。',z=9.0,col=mute)
h(629,'保留“达不到”这一类结果')
para(650,'低力段较平缓时，10 pN 下约 22.01 秒就达到自身平台的一半。但平台只有 0.536 nM，达到 0.5 nM 需 55.03 秒，继续延长也达不到 1 nM。用半平台时间代替固定阈值，会把“响应幅度不足”混同为“响应慢”。',z=10.1,lead=16,until=689)
call(707,'正文只需要一组三列图','保留 11 月图 3 的力和时间图，统一用零力平衡重算。旧图 4 里固定低力段、固定高力段和整体斜率变化的完整矩阵放进补充材料。分段斜率本身无法确定微观通道数。',66)
foot('11 月稿，第 8-14 页   /   12 月稿，补充式 S37-S39   /   表中数字为本次重算的模型值')

# 06. Common comparison
head('三组对照总览','哪一类改动会移动整条力和时间边界？','每行前两图展示同一设计的两端，右图把对应等值线与共同的 Bell 参考叠加。上色值均为增量 cAMP。')
buf=(ROOT/'figures/windows.pdf').read_bytes()
eqs.append((n-1,(L-4,119,R+3,119+(V+7)*156/183),buf))
h(601,'读图时先看长时边界，再看 30 秒的交点')
for j,(tit,bodyt) in enumerate([('第一行','改变速率比随力变化的斜率，长时力界从 8.23 移到 6.73 pN。等值线在图的上部仍然分开。'),('第二行','正反速率同比变化，长时力界同为 7.41 pN。观察时间缩短时，所需张力逐渐分开。'),('第三行','三组展开速率在两端重合。低力段较平缓时，10 pN 的刺激再久也达不到 1 nM。')]):
    y=627+j*38
    txt(L,y,tit,10,'b',teal)
    para(y,bodyt,x=L+57,w=V-57,z=9.8,lead=14.8,until=y+17)
para(756,'建议图 4 和图 5 各保留右列的等值线比较，配上相应的速率曲线。图 6 展开分段 Bell 的三幅热图。这样保留完整力程，也避免在正文反复铺陈相似图面。',z=9.3,lead=14.2,col=mute,until=775)
foot('本轮复算   /   受体张力为 0 至 20 pN，时间为 0.1 至 1000 秒。右列放大 5 至 20 pN、3 至 100 秒。')

# Baseline

head('两处必须改写','改变初始状态后，哪些原结论不再成立？','两版原始算法都可复现。下面两条限定来自统一零力平衡、扣除各自本底的决定。')
h(144,'一、三组高力速率相同，为什么增量 cAMP 还有差别？')
para(166,'11 月稿第 13 页的“高力重合”适用于全折叠制备。旧图 4C 让三条低力分支汇入同一条高力分支，因此低力斜率的改变也改变了零力截距。15 pN 下分子的终态占有率和弛豫时间相同，起点有别。',z=10.25,lead=16.2,until=203)
eq(225,r'\Delta c(T;f)=G_c\,[P(f)-P(0)]\,H(T;\tau(f)),\qquad u(0)=u_0 e^{10m(1-\rho)}',12.3)
rs=[]
for q in [.4,1.,1.6]:
    r=next(z for z in pick(bs,'lower',q) if num(z['force_pN'])==15.)
    rs.append([ff(q,1),ff(r['p_baseline'],6),ff(r['p_eq'],4),ff(r['tau_s'],3),ff(r['C_30s_folded_nM'],4),ff(r['dC_30s_equilibrium_nM'],4)])
table(252,[59,84,74,75,106,114],['低段 ρ','零力 P(0)','P(15)','τ (s)','全折叠 (nM)','平衡增量 (nM)'],rs,22.5,high=[1])
para(365,'同为 15 pN、30 秒。新口径的组间极差是 0.136 nM。若将每条响应除以自身平台，归一化曲线仍重合。',z=9.25,col=mute,lead=14.8,until=385)
h(413,'二、同一力点的多次读数能否区分零力速率和过渡距离？')
para(435,'11 月图 2 和 12 月补充式 S36 从全折叠起步，固定力下只出现 u(f) 这一组合。取 m 为过渡距离除以热能，构造三组在 10 pN 时 u 均为 0.03162 每秒的参数，固定回折律，比较 30 秒时的读数。',z=10.25,lead=16.2,until=470)
rs=[]
for r in rows('matched_at_10pN'):
    rs.append([ff(r['ku0_per_s'],4),ff(r['slope_per_pN'],4),*[ff(r[k],4) for k in ('folded_10_30_nM','dC_5_30_nM','dC_10_30_nM','dC_15_30_nM')]])
table(486,[88,85,112,75,76,76],['u0 (每秒)','m (每 pN)','折叠起点 10 pN','5 pN','10 pN','15 pN'],rs,22.5,high=[1])
para(597,'最后三列为各自平衡起点的 ΔcAMP，单位 nM。多个力点能明显放大不同参数组的差异。',z=9.1,col=mute)
para(628,'在 10 pN 下取 10 秒和 30 秒两次读数。若回折率和下游参数已知，零力平衡使读出还依赖 P(0)。参考模型对两个对数参数的灵敏度矩阵奇异值约为 7.13 和 0.00062 nM，较弱方向易受噪声影响。',z=10.2,lead=16.0,until=664)
call(698,'建议保留多力点设计，改写论证','单次浓度读数不足以确定两个未知参数。同一力下的完整时间曲线在扣本底后可含微弱的额外信息。宜联合拟合多个力点，并单独测定回折与下游增益。',68)
foot('11 月稿，第 7-9、13-15 页   /   12 月稿，补充式 S36、S39   /   baselines.csv、matched_at_10pN.csv')

# 07 pulse
head('建议图 7','交换脉冲顺序，检验前面得到的弛豫时间','两种输入都经历 6 pN 持续 60 秒和 12 pN 持续 20 秒。力值分布、总时长和力积分完全一致。')
chart_title(L,143,'A','先弱后强，或先强后弱')
chart_title(M+9,143,'B','两条曲线都积分到完全恢复')
key(L+3,164,[('先弱后强 LH',teal),('先强后弱 HL',orange)],239)
key(M+12,164,[('LH',teal),('HL',orange),('80 s 卸力',mute)],238)
p=Plot(L,185,244,155,(0,120),(-.5,14),[0,20,40,60,80,100,120],[0,6,12],'时间 (s)','受体张力 (pN)')
p.line([(0,6),(60,6),(60,12),(80,12),(80,0),(120,0)],teal,1.85)
p.line([(0,12),(20,12),(20,6),(80,6),(80,0),(120,0)],orange,1.35,[3,2])
p=Plot(M+9,185,244,155,(0,160),(0,4.15),[0,40,80,120,160],[0,1,2,3,4],'时间 (s)','ΔcAMP (nM)')
p.vt(80)
for typ,col in [('LH',teal),('HL',orange)]:
    p.line(xys([x for x in tr if x['order']==typ and x['model']=='both'],'t_s','cAMP_nM'),col)
table(363,[96,88,109,105,109],['加载顺序','峰值 (nM)','前 80 秒面积','恢复段面积','完整面积'],[[dict(LH='先弱后强',HL='先强后弱')[k],ff(c,3),ff(a),ff(b),ff(d)] for k,c,a,b,d in checks['pulse_peak_area80_tail_total']],23,fs=9.8)
para(455,'各面积单位为 nM·s，输入均为 600 pN·s。先强后弱的完整面积高约 17.5%，两条曲线峰值却只差约 0.016 nM。若在第 80 秒截断，先弱后强组约一半面积会被漏掉。',z=10.15,lead=16.2,until=480)
h(514,'第三段给出比峰值更有用的检验')
para(536,'定义 D 为 LH 的完整面积减去 HL 的完整面积。在两种次序之后、卸力之前都插入相同的 10 pN 探测段，持续 t 秒。令 J(t) 为加入后新的面积差减去 D。单一弛豫时间给出以下关系。',z=10.2,lead=16.3,until=572)
eq(598,r'R=\frac{J(10\ {\rm s})}{J(5\ {\rm s})}=1+e^{-5\ {\rm s}/\tau_{10}},\qquad \tau_{10}=\frac{-5\ {\rm s}}{\ln(R-1)},\qquad 1<R<2',13)
para(635,'参考组 J(5) = 14.88、J(10) = 23.94 nM·s。用未取整值求得 τ = 10.07 秒，再以同一指数关系预报 J(30) = 36.09 nM·s，直接积分结果相同。该检验要求下游线性、增益相同、充分恢复及 J(5) 可分辨。',z=10.15,lead=16.3,until=675)
call(699,'如何在实验中推翻这个解释','两种次序各做 0、5、10 秒三种时长，另留两条 30 秒曲线检验预测。若 J(5) 接近噪声或 R 超出开区间 (1, 2)，停止反演。若 30 秒结果系统偏离预报，需检验多状态动力学、恢复不足或下游非线性。',74,z=9.95)
foot('12 月稿，图 5 及式 10、补充注 6   /   两条浓度曲线取自存档，完整面积由末端状态解析补尾')
# 08 new insight
head('图 7 的设计含义','更快跨过阈值，会更好地保留加载顺序吗？','在这组脉冲中，两种目标偏好的速率不同。建议把这个结果放在图 7 最后一组分图。')
h(140,'沿用图 4 和图 5 的参数，不重新拟合')
vals=[]
for k,q,l in [('ratio',.9,'a = 0.9'),('ratio',1.1,'a = 1.1'),('speed',.5,'s = 0.5'),('speed',1.,'参考'),('speed',2.,'s = 2')]:
    p1=pick(ps,k,q)[0]
    vals.append([l,ff(sel(k,q)['T_10pN_s']),ff(p1['A_LH_minus_A_HL_nM_s']),ff(p1['ratio_J10_J5'],4),ff(p1['recovered_tau_s'])])
table(156,[82,119,104,95,115],['设计','10 pN 等待 (s)','D (nM·s)','J(10)/J(5)','反推 τ (s)'],vals,21.6,fs=9.65,high=[3])
para(309,'a 组的面积差改变，反推的 τ 保持不变。s 组从 0.5 增到 2 时，跨阈时间缩短约 45%，顺序差绝对值却缩小约 62%。第三段能区分“平台改变”和“速率同比改变”这两种理想情形。',z=10.2,lead=16.3,until=344)
chart_title(L,375,'A','加快速率缩短等待时间')
chart_title(M+9,375,'B','加载顺序差在中间速率最大')
pk=checks['specific_pulse_optimum']
p=Plot(L,399,244,166,(.01,10),(4,500),[.01,.1,1,10],[5,10,50,100,500],'速率倍率 s (对数轴)','10 pN 等待时间 (s，对数轴)',True,True)
p.line(xys(speed,'scale','T_10pN_for_1nM_s'),teal,1.85)
for z in [.5,1.,2.]:p.mark(z,num(sel('speed',z)['T_10pN_s']),teal,2.8)
p=Plot(M+9,399,244,166,(.01,10),(0,36),[.01,.1,1,10],[0,10,20,30],'速率倍率 s (对数轴)','顺序差 |D| (nM·s)',logx=True)
p.line(xys(speed,'scale','abs_contrast_nM_s'),blue,1.85)
for z in [.5,1.,2.]:p.mark(z,abs(num(pick(ps,'speed',z)[0]['A_LH_minus_A_HL_nM_s'])),blue,2.7)
p.vt(pk['s_opt'],orange);p.mark(pk['s_opt'],-pk['D_nM_s'],orange,3.2)
txt(p.X(.015),p.Y(30),'s = 0.249',8.5,'ab',orange)
eq(603,r'|D(s)|=|K|\frac{(1-e^{-As})(1-e^{-Bs})}{s},\qquad A=60\ {\rm s}/\tau_6,\quad B=20\ {\rm s}/\tau_{12}',12.9)
para(643,'这里的 τ 取参考速率，K 由两段和零力下的占有率、弛豫时间及增益确定。速率太慢时两段几乎来不及改变占有率，太快时切换后的记忆很短。两端的顺序差都趋于零。',z=10.25,lead=16.3,until=678)
call(701,'新增推论有明确的适用条件','该协议下，|D| 最大值约为 32.69 nM·s，出现在 s ≈ 0.249，此时 10 pN 等待时间为 27.37 秒。最大值随加载协议变化，不应把这个倍率当作天然 SEA 的最优值。解析式和求根过程随复算包提供。',72,z=9.95)
foot('本轮新增的模型扫描   /   speed_scan.csv、pulse_order.csv、probe_prediction.csv   /   没有新增实验测量')
# 09 editorial
head('合稿建议','把能改变结论的对照放进正文','开篇提出一条可检验的设计预测。结尾回到时间窗口和脉冲次序。说明在哪些条件下可以估计力积分。')
h(143,'建议英文摘要开头及核心结果')
ens(169,'How long must a receptor sustain tension to raise cAMP by a given amount? We model how unfolding and refolding of the GPR126 SEA domain set this force-duration window. In paired simulations, a more extended preparation can retain more native contacts. This observation motivates an independent kinetic calibration of the states assigned from extension.',z=10.85,lead=15.5,until=257)
ens(258,'At fixed molecular relaxation time, increasing the slope of the log rate ratio against force from 0.9 to 1.1 times its reference value lowers the tension needed for a 1 nM rise in 30 s from 8.78 to 7.08 pN. Scaling both rates from half to twice their reference values preserves steady occupancy. At 10 pN the wait falls from 18.59 to 10.29 s. For two pulses applied in opposite orders, the difference in integrated cAMP falls by 62%. A common third pulse tests the predicted relaxation time.',z=10.85,lead=15.5,until=365)
h(393,'补充材料应保留哪些对照？')
items=[
('保留并精简','集中放置 11 月图 2 的多力点定标、旧图 4 的分支控制、全折叠起点和阈值复核。旧图 6 保留局部和平均响应的比较。'),
('保留波形','11 月图 5 的周期与 DRG 波形在相同力积分下给出 337.37 与 247.36 nM·s。幅值分布也随之变化，故将这对曲线作为波形拓展。数字化的轴突张力经假设映射到受体。'),
('保留诊断','保留能量剖面的分块、重叠、平滑与条件概率上界。113 对相邻伞窗有 9 对触发诊断，2 nm 窗均值残差约 57 pm。须结合原始记录核查。'),
('移出主稿','将重复热图和带跳跃的速率模型归档。重构的 AI 对话可独立保存，避免将其当成逐字执行记录。保留真实脚本、数据来源和必要的使用披露。')]
for i,(hh,tt) in enumerate(items):
    y=407+i*57
    ln(L,y,R,y,faint,.55)
    txt(L,y+19,hh,10.35,'b',teal)
    para(y+18,tt,L+82,V-83,9.62,14.4,until=y+49)
h(665,'保留必要的证据边界')
para(688,'小扰动、已定标增益及完整恢复条件下，信号面积才近似反映相对本底的力积分。图 7 说明大范围加载时，力积分相同仍可产生不同面积。1 nM 是模型比较参照。实验分辨率需结合实测噪声。',z=10.1,lead=15.8,until=726)
para(749,'投稿前仍要核对生产轨迹、运行输入和完整糖基化拓扑的获取方式，确认图 1 的 BioRender 授权、作者贡献及利益声明。两版原文此次均未改写。',z=9.5,lead=15,col=mute,until=770)
foot('11 月稿，图 5-7、讨论及补充材料   /   12 月稿，第 12-13 页和补充注 6-7   /   数值核验记录见 checks.json')
C.showPage();C.save()
doc=fitz.open(QA/'base.pdf')
for p,rect,buf in eqs:
    fx=fitz.open(stream=buf,filetype='pdf')
    doc[p].show_pdf_page(fitz.Rect(*rect),fx,0)
    fx.close()
doc.set_toc(outline)
doc.set_metadata({'title':'GPR126 | 两版审阅与七图取舍','author':'Editorial review','subject':'Force-duration response windows and SEA kinetics','keywords':'GPR126, SEA, cAMP, manuscript comparison, 2026-12-18'})
doc.save(PDF,garbage=4,deflate=True,clean=True)
doc.close()
for j,(pg,x,y,wd,z,tx) in enumerate(pos):
    for pp,u,v,w,sz,ss in pos[j+1:]:
        if pp!=pg:break
        if min(x+wd,u+w)-max(x,u)>.85 and min(y+z*.13,v+sz*.13)-max(y-z*.78,v-sz*.78)>1.2:
            fault.append((pg,'overlap',tx[:18],ss[:18]))
print('Pages',n,'text runs',len(pos),'equations',len(eqs),'faults',len(fault),'output bytes',PDF.stat().st_size)
for j in fault[:30]:print(j)
assert n==10

