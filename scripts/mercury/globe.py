# color globe from the map tiles: python globe.py LAT LON KM out.npz [bands]
import os
import sys,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from maps import *
NM=["433","480","559","629","749","828","899","996"]
if __name__=="__main__":
    la,lo,km=map(float,sys.argv[1:4]); t=time.time(); lat,lon,ok=ortho(la,lo,km/2,pad=24); B=list(range(8))
    names=sorted(n for n in ROWS if "MDR_064PPD_H" in n and "_2700_" not in n); import os; miss=[n for n in names if not os.path.exists(T+n+".npz")]; print("missing tiles",[m[-6:] for m in miss])
    a,W=sample([n for n in names if n not in miss],lat,lon,B,ok=ok); a,n0,n1,h=mend(a,ok,lat,lon,B,W); print('gaps',n0,'left for smoothing',n1,'of',ok.sum())
    # twice the size first, then averaged down, so crater rims near the edge stay smooth
    q=lambda x:x.reshape(x.shape[0]//2,2,x.shape[1]//2,2); c=q(ok.astype(np.float32)).mean((1,3)); a=np.stack([q(np.where(ok,x,0)).mean((1,3)) for x in a]); h=q(h).any((1,3)); ok=c>.1
    np.savez(sys.argv[4],ok=ok,gap=h,km=km,lat0=la,lon0=lo,**{k:a[i].astype(np.float32) for i,k in enumerate(NM)}); print(a.shape,round(time.time()-t),"s")
