# evens out the ragged edge near the poles, where the Sun is so low that much of the ground is shadow: python pole.py globe.npz out.npz
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from maps import *
from scipy.ndimage import distance_transform_edt,gaussian_filter,median_filter,zoom
z=dict(np.load(sys.argv[1])); km=float(z["km"]); n=z["749"].shape[0]; K=[k for k in z if k.isdigit()]; u=(np.arange(n)-n/2+.5)*km; X,Y=np.meshgrid(u,-u); rr=np.hypot(X,Y); ok=rr<R0-km*.5
Z=np.sqrt(np.maximum(R0**2-rr**2,0)); a=np.radians(float(z["lat0"])); lat=np.abs(np.degrees(np.arcsin(np.clip((Y*np.cos(a)+Z*np.sin(a))/R0,-1,1)))); edge=np.clip((R0-rr)/km,0,None)
near=np.clip((lat-66)/8,0,1)
gap=z["gap"]&(near>.5)
def local(x):
    x=np.where(gap|(edge<3),0,x)
    # typical brightness of the lit ground around each point
    f=4; m=n//f*f; s=x[:m,:m].reshape(m//f,f,m//f,f).max((1,3)); i=distance_transform_edt(s<.02,return_indices=True)[1]; s=median_filter(s[tuple(i)],11); s=gaussian_filter(s,3); return np.pad(zoom(s,f,order=1),((0,n-m),(0,n-m)),mode="edge")
M={k:local(z[k])*.8 for k in K}; top=Y>0; rim=(near>0)&(edge>30)&(edge<160)&(z["749"]>.02)
# the filled edge takes the usual color of the ground just inside it
for k in K:
    if k!="749": M[k]=M["749"]*np.where(top,np.median(z[k][rim&top]/z["749"][rim&top]),np.median(z[k][rim&~top]/z["749"][rim&~top]))
ref=z["749"]/np.maximum(M["749"],1e-4)
floor=near*np.where(edge<14,.85-.35*edge/14,.5); fill=ok&(ref<floor); print("changed",fill.sum(),"of",ok.sum(),"share",round(float(fill.sum()/ok.sum())*100,2),"%")
blend=np.where(gap,1,near*np.clip(1-(edge-4)/10,0,1))
for k in K: z[k]=np.where(ok,np.where(fill,M[k]*floor,z[k]),0).astype(np.float32); z[k]=(z[k]*(1-blend)+np.where(ok,M[k],0)*blend).astype(np.float32)
z["ok"]=ok; np.savez(sys.argv[2],**z)
