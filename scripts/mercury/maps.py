# samples MESSENGER map tiles at any latitude and longitude: python maps.py VIEW ... (see views below)
import os
import csv,glob,json,sys,numpy as np
from scipy.ndimage import map_coordinates
R0=2439.4; T=os.environ["MERCURY_WORK"]+"/tiles/"
ROWS={r[3].strip():[x.strip() for x in r] for v in (5001,6001,7301) for r in csv.reader(open(f"{os.environ["MERCURY_WORK"]}/idx/{v}_INDEX.TAB"))}
def where(name,lat,lon):
    # zero based row and column of each point in a tile, and which points the tile holds
    r=ROWS[name]; h,w=int(r[8]),int(r[9]); scale=float(r[14])/1000; L0,S0,top,bot=map(float,(r[16],r[17],r[18],r[19]))
    if r[11].startswith("POLAR"):
        sg=1 if float(r[12])>0 else -1; rho=2*R0*np.tan(np.radians(90-sg*lat)/2)/scale; l=np.radians(lon)
        S=S0+rho*np.sin(l); L=L0+sg*rho*np.cos(l); m=(S>=1)&(S<=w)&(L>=1)&(L<=h)
    else:
        k=np.pi/180*R0/scale; d=(lon-float(r[13])+180)%360-180; S=S0+d*k*np.cos(np.radians(float(r[12]))); L=L0-lat*k
        m=(S>=0.49)&(S<=w+0.51)&(lat<=top+1e-6)&(lat>=bot-2e-3)
    return L-1,S-1,m
def sample(names,lat,lon,bands,order=1,pole_edge=62.0,ok=None):
    # all tiles onto the wanted points; polar tiles fade in between pole_edge and 65 degrees
    out=np.zeros((len(bands),)+lat.shape,np.float32); W=np.zeros(lat.shape,np.float32)
    for n in names:
        L,S,m=where(n,lat,lon)
        if ok is not None: m=m&ok
        polar=ROWS[n][11].startswith("POLAR"); a=np.abs(lat); f=np.clip((a-pole_edge)/(65-pole_edge),0,1)
        wt=(f if polar else np.where(a>pole_edge,1-f,1)); m=m&(wt>0)
        if not m.any(): continue
        A=np.load(T+n+".npz")["a"]; y,x=L[m],S[m]; y0,x0=int(max(y.min()-4,0)),int(max(x.min()-4,0)); y1,x1=int(y.max()+5),int(x.max()+5)
        for i,b in enumerate(bands):
            t=A[b,y0:y1,x0:x1].astype(np.float32); v=map_coordinates(t,[y-y0,x-x0],order=order,mode="nearest"); 
            if i==0: g=map_coordinates((A[:,y0:y1,x0:x1]>0).all(0).astype(np.float32),[y-y0,x-x0],order=1,mode="nearest")>0.999; G=g; ww=wt[m]*g; W[m]+=ww
            out[i][m]+=np.where(G,v,0)*ww
    return np.where(W>1e-3,out/np.maximum(W,1e-3),0)/2e5,W
def ortho(lat0,lon0,km,half=None,pad=12):
    # view from far away over a point, north up; half limits the picture to a square around the middle
    N=2*int(np.ceil((half or R0)/km)+(0 if half else pad)); u=(np.arange(N)-N/2+.5)*km; X,Y=np.meshgrid(u,-u); rr=X**2+Y**2; ok=rr<R0**2; Z=np.sqrt(np.where(ok,R0**2-rr,0))
    a,o=np.radians(lat0),np.radians(lon0); z=Y*np.cos(a)+Z*np.sin(a); q=Z*np.cos(a)-Y*np.sin(a)
    return np.degrees(np.arcsin(np.clip(z/R0,-1,1))),np.degrees(o+np.arctan2(X,q)),ok
def azim(lat0,lon0,km,half):
    # equal area view around a point
    N=2*int(half/km); u=(np.arange(N)-N/2+.5)*km; X,Y=np.meshgrid(u,-u); r=np.hypot(X,Y); c=2*np.arcsin(np.clip(r/2/R0,0,1)); a=np.radians(lat0)
    lat=np.arcsin(np.clip(np.cos(c)*np.sin(a)+np.where(r>0,Y*np.sin(c)*np.cos(a)/np.maximum(r,1e-9),0),-1,1)); lon=np.radians(lon0)+np.arctan2(X*np.sin(c),r*np.cos(a)*np.cos(c)-Y*np.sin(a)*np.sin(c))
    return np.degrees(lat),np.degrees(lon),np.ones_like(r,bool)

def mend(a,ok,lat,lon,bands,W):
    # gaps: first the archive's own fuller south pole tile, then small holes smoothed over from their rims
    from scipy.ndimage import distance_transform_edt,gaussian_filter
    h=ok&(W<1e-3); n0=int(h.sum()); s="MDIS_MDR_064PPD_2700_H15SP4"
    if h.any() and (lat[h]<-54).any():
        b,w=sample([s],lat,lon,bands,pole_edge=54,ok=h); k=h&(w>1e-3); a[:,k]=b[:,k]; h=h&~k
    n1=int(h.sum())
    if n1:
        i=distance_transform_edt(~(ok&~h),return_indices=True)[1]
        for x in a: f=x[tuple(i)]; x[h]=gaussian_filter(np.where(ok,f,f),2)[h]
    return a,n0,n1,h
