# turns a regional mosaic upright and crops it to the part every filter saw: python regional.py PRODUCT
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.ndimage import rotate,binary_erosion
def rect(m):
    # largest all-true rectangle, found on a thinned mask
    h,w=m.shape; H=np.zeros(w,int); best=(0,)
    for y in range(h):
        H=np.where(m[y],H+1,0); st=[]
        for x in range(w+1):
            c=H[x] if x<w else 0; s=x
            while st and st[-1][1]>=c: s,hh=st.pop(); a=hh*(x-s); best=max(best,(a,y-hh+1,y+1,s,x))
            st.append((s,c))
    return best
def crop(z):
    K=[k for k in z.files if k.isdigit()]; ok=binary_erosion(z["ok"],iterations=14,border_value=0); f=6; b=(0,)
    for ang in range(-45,45,3):
        r=rotate(ok[::f,::f].astype(np.float32),ang,order=1,reshape=True)>.98; q=rect(r)
        if q[0]>b[0]: b=q+(ang,)
    a=b[5]; y0,y1,x0,x1=(v*f for v in b[1:5]); o={k:np.clip(rotate(z[k],a,order=3,reshape=True)[y0+f:y1-f,x0+f:x1-f],0,None).astype(np.float32) for k in K}; return o,a
if __name__=="__main__":
    for p in sys.argv[1:]:
        z=np.load(f"{os.environ["MERCURY_WORK"]}/rtm/{p}.npz"); o,a=crop(z); s=next(iter(o.values())).shape; np.savez(f"{os.environ["MERCURY_WORK"]}/rtm/{p}_crop.npz",ok=np.ones(s,bool),km=z["km"],turn=a,**o); print(p,s,"turned",a)
