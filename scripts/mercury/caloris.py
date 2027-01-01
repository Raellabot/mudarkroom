# Caloris basin from the map tiles: python caloris.py md3|mdr KM HALF out.npz
import os
import sys,time,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from maps import *
kind,km,half,out=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),sys.argv[4]; t=time.time()
lat,lon,ok=azim(31.5,162.7,km,half); tag={"md3":"MD3_128PPD","mdr":"MDR_064PPD"}[kind]
names=sorted(n for n in ROWS if tag in n and os.path.exists(T+n+".npz") and "H15" not in n); NM=["433","749","996"] if kind=="md3" else ["433","480","559","629","749","828","899","996"]
a,W=sample(names,lat,lon,list(range(len(NM))),order=3 if kind=="md3" else 1,pole_edge=90 if kind=="md3" else 62)
h=W<1e-3; print('gaps',h.sum()); a=mend(a,ok,lat,lon,list(range(len(NM))),W)[0]; np.savez(out,ok=ok,km=km,**{k:a[i].astype(np.float32) for i,k in enumerate(NM)}); print(a.shape,"holes",(W<1e-3).sum(),"of",W.size,round(time.time()-t),"s")
