# sharp gray layer from a NAC mosaic, laid on the same view as a finished color mosaic: python nac.py SEQ color.npz KM out.npz
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mos import *
from scipy.ndimage import zoom
SEQ,COL,KM,OUT=sys.argv[1],sys.argv[2],float(sys.argv[3]),sys.argv[4]
def box(G,ok,c):
    # rows and columns of the picture that a frame can touch, found on a thinned grid
    S,L=c.px(G[::16,::16]); m=ok[::16,::16]&(S>-60)&(S<1084)&(L>-60)&(L<1084); y,x=np.nonzero(m)
    return None if not len(y) else np.s_[max(0,y.min()*16-16):y.max()*16+32,max(0,x.min()*16-16):x.max()*16+32]
def one(r):
    c=cam(r); b=box(G,ok,c)
    if b is None: return None
    a=geo.read(D+r["file"])[0]; g,o=G[b],ok[b]; p=project(a,c,g,o,120); m=p[1]>0
    if m.sum()<20000: return None
    ref=REF[b]; mv=[]
    for it in range(3):
        q=shift(p[0],m,ref,ref>0.004,48)
        if not q or q[2]<0.3: break
        yy,xx=np.nonzero(p[1]>0.3); i,j=int(np.median(yy)),int(np.median(xx)); S,L=c.px(g[[i,i,i+1],[j,j+1,j]]); J=np.array([[S[1]-S[0],S[2]-S[0]],[L[1]-L[0],L[2]-L[0]]]); d=J@np.array([q[1],q[0]]); c.ds+=d[0]; c.dl+=d[1]; mv.append(np.hypot(q[0],q[1])); p=project(a,c,g,o,120); m=p[1]>0
    k=m&(ref>0.01)&(p[0]>0.005); gain=np.median(ref[k]/p[0][k]) if k.sum()>5000 else np.nan
    # brightness follows the color mosaic slowly across the frame, so the seams cannot show
    w=np.where(k,1.0,0).astype(np.float32); s1=60; num=gaussian_filter(np.where(k,ref,0),s1); den=gaussian_filter(np.where(k,p[0],0),s1); R=np.where(gaussian_filter(w,s1)>0.02,num/np.maximum(den,1e-5),gain); R=np.clip(R,gain*0.6,gain*1.6)
    return b,(np.nan_to_num(p[0]*R)).astype(np.float32),p[1].astype(np.float32),[r["pid"],[round(float(x),2) for x in mv],round(float(q[2]),3) if q else None,round(float(gain),3)]
if __name__=="__main__":
    t=time.time(); geo.furnish(True); z=np.load(COL); G,ok=grid(z["sc"],KM); n=ok.shape[0]; k0=float(z["km"]); n0=z["749"].shape[0]
    x=((np.arange(n)+.5-n/2)*KM/k0+n0/2-.5); REF=map_coordinates(np.nan_to_num(z["749"]),np.meshgrid(x,x,indexing="ij"),order=1,output=np.float32); G=G.astype(np.float64)
    A=np.zeros(ok.shape,np.float32); W=np.zeros(ok.shape,np.float32)
    import concurrent.futures as cf
    with cf.ProcessPoolExecutor(4,mp_context=mp.get_context("fork"),initializer=geo.furnish) as p:
        for o in p.map(one,load(SEQ)):
            if not o: continue
            b,v,w,i=o; print(*i,flush=True)
            if i[2] is None or i[2]<0.3: continue
            A[b]+=v*w**2; W[b]+=w**2
    np.savez_compressed(OUT,nac=np.where(W>0,A/np.maximum(W,1e-9),0),ref=REF,ok=ok,km=KM,sc=z["sc"]); print("covered",((W>0)&ok).sum()/ok.sum(),round(time.time()-t),"s")
