# single pointing set: python one.py SEQ KM out.npz
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mos import *
geo.furnish(True); R=load(sys.argv[1]); R=[r for r in R if r["filt"]!="2"]; cs=[cam(r) for r in R]; i7=[r["filt"] for r in R].index("7")
G,ok=grid(cs[i7].sc,float(sys.argv[2])); A=[geo.read(D+r["file"])[0] for r in R]
ref=project(A[i7],cs[i7],G,ok); out={}
for r,c,a in zip(R,cs,A):
    for it in range(2):
        p=project(a,c,G,ok); q=shift(p[0],p[1]>0,ref[0],ref[1]>0)
        if it==0:
            # turn the offset in the picture into an offset in the camera
            n=ok.shape[0]//2; S,L=c.px(G[[n,n,n+1],[n,n+1,n]]); J=np.array([[S[1]-S[0],S[2]-S[0]],[L[1]-L[0],L[2]-L[0]]]); d=J@np.array([q[1],q[0]]); c.ds+=d[0]; c.dl+=d[1]
    print(r["filt"],r["wl"],"moved px",round(c.ds,2),round(c.dl,2),"left",np.round(q[:3],3),flush=True)
    out[str(round(float(r["wl"])))]=np.nan_to_num(p[0])
np.savez_compressed(sys.argv[3],sc=cs[i7].sc,km=float(sys.argv[2]),ok=ok,**out); print(ok.shape,list(out))
