from pathlib import Path
import fitz, numpy as np, json
from PIL import Image, ImageOps
D=Path("qa")
doc=fitz.open(next(Path("output/pdf").glob("*.pdf")))
thumbs=[];ls=[]
for i,p in enumerate(doc):
    pm=p.get_pixmap(matrix=fitz.Matrix(1.42,1.42),alpha=False)
    im=Image.frombytes('RGB',(pm.width,pm.height),pm.samples)
    im.save(D/f'page{i+1}.png')
    tmp=im.resize((422,597),Image.Resampling.LANCZOS)
    thumbs.append(tmp)
    t=p.get_text()
    assert '\ufffd' not in t and len(t)>440
    bb=[b[:4] for b in p.get_text('blocks') if b[6]==0]
    assert min(r[0] for r in bb)>18 and max(r[2] for r in bb)<p.rect.width-10
    assert not list(p.widgets())
    print(i+1,len(t),int(min(r[0] for r in bb)),int(max(r[2] for r in bb)),len(p.get_images()),len(p.get_drawings()))
    ls.append(t)
assert len(doc)==len(doc.get_toc())==10
assert all(x in '\n'.join(ls) for x in ['8.78','10.29','7.6032','0.3635','0.242','60.8%','36.09','32.69','0.249','0.00062'])
for i in range(3):
    board=Image.new('RGB',(3*428+6,609),'#9cabb1')
    for j in range(3):board.paste(thumbs[3*i+j],(6+428*j,6))
    board.save(D/f'compare{i+1}.png')
print('Outline:',len(doc.get_toc()),'entries. Fonts:',[(f[3],f[4]) for f in doc[3].get_fonts()][:15])
(D/'extracted.txt').write_text('\n\f'.join(ls),encoding='utf-8')

