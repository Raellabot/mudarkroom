# ties the broad color of a flyby mosaic to the orbital color map, leaving detail alone: python tie.py in.npz out.npz
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from maps import *; import os
from mos import grid
from scipy.ndimage import gaussian_filter,zoom
z=np.load(sys.argv[1]); sc,km=z["sc"],float(z["km"]); inc=z["inc"].astype(np.float32); F={k:z[k] for k in z.files if k.isdigit()}; st=4; n=inc.shape[0]
G,ok=grid(sc,km); g=G[::st,::st]; o=ok[::st,::st]; g=np.where(o[...,None],g,1.0); lat=np.degrees(np.arcsin(np.clip(g[...,2]/R0,-1,1))); lon=np.degrees(np.arctan2(g[...,1],g[...,0]))
names=sorted(x for x in ROWS if "MDR_064PPD_H" in x and os.path.exists(T+x+".npz")); M,W=sample(names,lat,lon,list(range(8)),ok=o); wl=np.array([433,480,559,629,749,828,899,996.])
def small(a): return gaussian_filter(np.nan_to_num(a),1.5)[::st,::st]
good=o&(W>.5)&(inc[::st,::st]<78)&(small(F["749"])>.01); sig=float(sys.argv[3])/km/st if len(sys.argv)>3 else 300/km/st
def low(x): w=gaussian_filter(good.astype(np.float32),sig); return gaussian_filter(np.where(good,x,0),sig)/np.maximum(w,1e-4)
out={k:z[k] for k in z.files if k not in F}; f7=small(F["749"]); out["749"]=F["749"]
for k,a in F.items():
    if k=="749": continue
    i=np.searchsorted(wl,float(k)); i=min(max(i,1),7); t=np.clip((float(k)-wl[i-1])/(wl[i]-wl[i-1]),0,1); m=M[i-1]*(1-t)+M[i]*t
    r=low(np.where(good,np.log(np.maximum(small(a),1e-4)/np.maximum(f7,1e-4)),0))-low(np.where(good,np.log(np.maximum(m,1e-4)/np.maximum(M[4],1e-4)),0)); r-=np.median(r[good])
    print(k,"broad color moved by up to",round(float(np.percentile(np.abs(r[good]),98))*100,1),"%, typical",round(float(np.median(np.abs(r[good])))*100,1),"%"); c=np.exp(-np.clip(r,-.1,.1)); c=zoom(c,st,order=1)[:n,:n]; c=np.pad(c,((0,n-c.shape[0]),(0,n-c.shape[1])),mode="edge"); out[k]=(a*c).astype(np.float32)
np.savez_compressed(sys.argv[2],**out)
