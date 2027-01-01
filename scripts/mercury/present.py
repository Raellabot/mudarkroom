# finished pictures as the darkroom page draws them, plus black-point strips: python present.py stack.npz NAME "Title" r,g,b stretch black white saturation [eye]
import os
import sys,json,numpy as np,os
from PIL import Image,ImageDraw,ImageFont
Q=8.0; PCT=[0.5,1,2,5,10,15,20,25,30,40,50,60,70,75,80,90,95,99]
CREDIT="Data: NASA/Johns Hopkins University Applied Physics Laboratory/Carnegie Institution of Washington (MESSENGER). Developed by RRR + Claude. Not made or endorsed by NASA."
def font(kind,size):
    F={"head":["/usr/share/fonts/opentype/inter/InterDisplay-SemiBold.otf"],"body":[os.environ["MERCURY_WORK"]+"/fonts/texgyretermes-regular.otf"]}[kind]
    return ImageFont.truetype(next(f for f in F if os.path.exists(f)),size)
def encode(z,keys,body=None):
    L={}
    for k in keys:
        a=np.nan_to_num(z[k]).astype(np.float32); v=a[a>0] if body is None else a[body&(a>0)]; top=float(np.percentile(v,99.7)); v=v/top
        L[k]=(a/top,{p:float(np.percentile(v,p)) for p in PCT})
    return L
def render(L,cols,black,stretch,white,sat,weights=None):
    s=0; n=max(len(L),3)
    for i,(k,(a,p)) in enumerate(L.items()):
        b=float(np.interp(black,list(p),list(p.values()))) if black>0 else 0; x=np.maximum(a-b,0)/max(1-b,1e-6); s=s+x[...,None]*np.array(cols[k],np.float32)*(weights or {}).get(k,1)
    s=s*3.0/n; I=s.mean(-1); slope=0.1/np.arcsinh(0.1*Q); fac=np.where(I>0,np.arcsinh(I*Q/stretch)*slope/np.maximum(I,1e-12),0); rgb=s*fac[...,None]
    rgb=rgb/np.maximum(rgb.max(-1,keepdims=True),1); rgb=np.clip(rgb/(white/100),0,1); l=(rgb@np.array([.2126,.7152,.0722],np.float32))[...,None]
    return Image.fromarray((np.clip(l+(rgb-l)*sat,0,1)*255+.5).astype(np.uint8))
def strip(pics,title,path,values=(1,25,50,75)):
    w=600; h=int(w*pics[0].height/pics[0].width); c=Image.new("RGB",(4*w+60,h+215),"#0e0d0c"); d=ImageDraw.Draw(c)
    for i,(p,v) in enumerate(zip(pics,values)): x=12+i*(w+12); c.paste(p.resize((w,h),Image.LANCZOS),(x,12)); d.text((x,h+22),f"Black point {v}%",font=font("head",22),fill="#fff")
    d.text((34,h+88),title+", black point comparison",font=font("head",36),fill="#f6c6bd"); d.text((34,h+145),CREDIT,font=font("body",30),fill="#fff"); c.save(path,quality=92)
