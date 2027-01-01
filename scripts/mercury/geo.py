# camera geometry for MESSENGER WAC/NAC frames from SPICE kernels, and a mosaic builder
import glob, numpy as np, os, re, spiceypy as s
K=os.environ["MERCURY_WORK"]+"/nk/"; R0=2439.4
def furnish(sub=True):
    s.kclear()
    for f in ["naif0011.tls","messenger_2548.tsc","msgr_v231.tf","msgr_mdis_v160.ti","pck00010_msgr_v23.tpc","msgr_de405_de423s.bsp","msgr_040803_091031_120401.bsp",*[x for x in ("msgr_0801_v03.bc","msgr_0810_v04.bc") ],"msgr_mdis_gm040819_150430v1.bc","msgr_mdis_sc040812_150430v1.bc"]+(["msgr_mdis_sc050727_100302_sub_v1.bc"] if sub else []): s.furnsh(K+f)
def read(p):
    b=open(p,"rb").read(); h=b[:16000].decode("latin1")
    g=lambda k:re.search(r"^\s*\^?"+re.escape(k)+r"\s*=\s*([^\r\n]+)",h,re.M).group(1).strip()
    rb=int(g("RECORD_BYTES")); i=int(re.search(r"\^IMAGE\s*=\s*(\d+)",h).group(1))
    n,m=int(re.search(r"^\s+LINES\s*=\s*(\d+)",h,re.M).group(1)),int(re.search(r"^\s+LINE_SAMPLES\s*=\s*(\d+)",h,re.M).group(1))
    st=re.search(r"SAMPLE_TYPE\s*=\s*(\S+)",h).group(1)
    a=np.frombuffer(b,"<f4" if st=="PC_REAL" else ">f4",n*m,(i-1)*rb).reshape(n,m).astype(np.float32)
    return a,h
class Cam:
    def __init__(c,nac,filt,et,fpt):
        c.ins="-236820" if nac else f"-2368{filt:02d}"; c.frame="MSGR_MDIS_NAC" if nac else "MSGR_MDIS_WAC"
        k=s.gdpool(f"INS{c.ins}_FL_TEMP_COEFFS",0,6); c.f=sum(k[i]*fpt**i for i in range(len(k)))
        c.dx=s.gdpool(f"INS{c.ins}_OD_T_X",0,10); c.dy=s.gdpool(f"INS{c.ins}_OD_T_Y",0,10)
        c.its=s.gdpool(f"INS{c.ins}_ITRANSS",0,3); c.itl=s.gdpool(f"INS{c.ins}_ITRANSL",0,3)
        # light time and aberration corrected position, in the body fixed frame
        p,lt=s.spkpos("MERCURY",et,"J2000","LT+S","MESSENGER"); c.lt=lt
        c.b2j=s.pxform("IAU_MERCURY","J2000",et-lt); c.sc=-c.b2j.T@p; c.j2c=s.pxform("J2000",c.frame,et); c.M=c.j2c@c.b2j
        c.ds=c.dl=0.0; c.rot=0.0
    def px(c,G):
        # body fixed ground points (...,3) to zero based sample and line
        v=(G-c.sc)@c.M.T; x=c.f*v[...,0]/v[...,2]; y=c.f*v[...,1]/v[...,2]
        T=(1,x,y,x*x,x*y,y*y,x**3,x*x*y,x*y*y,y**3)
        X=sum(a*t for a,t in zip(c.dx,T)); Y=sum(a*t for a,t in zip(c.dy,T))
        S=c.its[0]+c.its[1]*X+c.its[2]*Y; L=c.itl[0]+c.itl[1]*X+c.itl[2]*Y
        if c.rot: S,L=S-c.rot*L,L+c.rot*S
        return S+511.5+c.ds,L+511.5+c.dl
