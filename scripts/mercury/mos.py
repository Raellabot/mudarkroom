# builds one full-disk mosaic per filter from a WAC set: python mos.py SEQ out.npz KM_PER_PX
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import frames_index as fb,geo,json,multiprocessing as mp,numpy as np,spiceypy as s,time
from scipy.ndimage import map_coordinates,gaussian_filter,distance_transform_edt,binary_erosion
D=os.environ["MERCURY_WORK"]+"/fr/"; R0=geo.R0
def cam(r):
    return geo.Cam("NAC" in r["inst"],int(r["filt"]),s.str2et(r["t"])+float(r["exp"])/2000,float(r["fpt"]))
def grid(sc,km,pad=12):
    # view from the point sc: image plane through the planet center, north up; returns ground points and the disk mask
    d=np.linalg.norm(sc); z=sc/d; n=np.array([0,0,1.0]); x=np.cross(n,z); x/=np.linalg.norm(x); y=np.cross(z,x)
    rad=R0/np.sqrt(1-(R0/d)**2)  # apparent radius on the plane through the center
    N=2*int(np.ceil(rad/km)+pad); u=(np.arange(N)-N/2+0.5)*km
    U,V=np.meshgrid(u,-u); P=U[...,None]*x+V[...,None]*y; w=P-sc; w/=np.linalg.norm(w,axis=-1,keepdims=True)
    b=w@sc; disc=b*b-(d*d-R0*R0); ok=disc>0; t=-b-np.sqrt(np.where(ok,disc,0)); G=sc+t[...,None]*w
    return np.where(ok[...,None],G,np.nan).astype(np.float64),ok
def project(a,c,G,ok,wmax=140):
    # brightness of the ground points in this frame and a feather weight
    S,L=c.px(G); n=G/R0; to=c.sc-G; mu=(n*to).sum(-1)/np.linalg.norm(to,axis=-1)
    h,w=a.shape; good=np.isfinite(a)&(a>-1)
    in_=ok&(mu>0.02)&(S>8)&(S<w-9)&(L>4)&(L<h-5)
    out=np.full(ok.shape,np.nan,np.float32); wt=np.zeros(ok.shape,np.float32)
    f=np.where(good,a,0)
    bad=map_coordinates((~good).astype(np.float32),[L[in_],S[in_]],order=1)
    out[in_]=np.where(bad>0.01,np.nan,map_coordinates(f,[L[in_],S[in_]],order=3))
    e=np.minimum.reduce([S-8,w-9-S,L-4,h-5-L]); wt[in_]=np.clip(e[in_]/wmax,0.01,1); wt[~np.isfinite(out)]=0
    return out,wt
def load(seq):
    R=[r for r in fb.load() if r["seq"]==seq and "_IF_" in r["pid"]]
    for k,r in enumerate(R): r["k"]=k
    return R
def hp(a,m,s1=1.0,s2=12):
    # high pass of a masked picture
    f=np.where(m,a,0); w=m.astype(np.float32)
    g=lambda q:gaussian_filter(f,q)/np.maximum(gaussian_filter(w,q),1e-3)
    return np.where(binary_erosion(m,iterations=6),g(s1)/np.maximum(g(s2),1e-4)-1,0)
def shift(a,ma,b,mb,win=24):
    # sub-pixel offset of a relative to b (rows, columns) from the overlap, with a quality number
    m=ma&mb
    if m.sum()<4000: return None
    yy,xx=np.nonzero(m); sl=np.s_[yy.min():yy.max()+1,xx.min():xx.max()+1]
    A,B=hp(a[sl],m[sl]),hp(b[sl],m[sl]); lim=4*np.std(B[m[sl]]); A=np.clip(A,-lim,lim); B=np.clip(B,-lim,lim)
    sh=[int(2**np.ceil(np.log2(x+2*win))) for x in A.shape]
    F=np.fft.irfft2(np.fft.rfft2(A,sh)*np.conj(np.fft.rfft2(B,sh)),sh); F/=np.sqrt((A**2).sum()*(B**2).sum())+1e-12
    F=np.roll(F,(win,win),(0,1))[:2*win+1,:2*win+1]; i,j=np.unravel_index(F.argmax(),F.shape); q=F[i,j]
    if not(0<i<2*win and 0<j<2*win): return None
    p=lambda l,c,r:0.5*(l-r)/(l-2*c+r+1e-12)
    return i-win+p(F[i-1,j],F[i,j],F[i+1,j]),j-win+p(F[i,j-1],F[i,j],F[i,j+1]),float(q),int(m.sum())
