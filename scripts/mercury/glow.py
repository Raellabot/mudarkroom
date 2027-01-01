# takes the camera's own scattered light off the night side and out of the shadows: python glow.py in.npz out.npz YYYY-MM-DDTHH:MM
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import geo,numpy as np,spiceypy as s
from scipy.ndimage import distance_transform_edt,gaussian_filter,map_coordinates,percentile_filter
from mos import grid
CAP = float(os.environ.get("GLOW_CAP", "80"))  # 97 for the January 2008 flyby, whose glow is stronger near the middle
def incidence(sc,km,t):
    G,ok=grid(sc,km); et=s.str2et(t); p,_=s.spkpos("SUN",et,"IAU_MERCURY","LT+S","MERCURY"); u=p/np.linalg.norm(p)
    return np.nan_to_num(np.degrees(np.arccos(np.clip((G@u)/geo.R0,-1,1))),nan=180),ok
def under(a,inc,ok,f=4):
    # level of the darkest ground near each point, measured in the dark and in the long shadows, then held over the day side
    h,w=(x//f*f for x in a.shape); r=lambda x:x[:h,:w].reshape(h//f,f,w//f,f)
    d=np.where(r(ok&(a!=0)).all((1,3)),r(a).mean((1,3)),np.nan); i=r(inc).mean((1,3)); k=max(5,int(70/f*a.shape[0]/2000)|1)
    b=percentile_filter(np.where(np.isfinite(d),d,9),8,size=k); use=np.isfinite(d)&(i>91)&(b<1)
    b=np.minimum(b,np.percentile(b[np.isfinite(d)&(i>94)&(b<1)],CAP)); b=b[tuple(distance_transform_edt(~use,return_indices=True)[1])]; b=gaussian_filter(b,k/2)
    y=(np.arange(a.shape[0])+.5)/f-.5; x=(np.arange(a.shape[1])+.5)/f-.5
    return map_coordinates(b,np.meshgrid(y,x,indexing="ij"),order=1,mode="nearest").astype(np.float32)
if __name__=="__main__":
    geo.furnish(True); z=np.load(sys.argv[1]); sc,km=z["sc"],float(z["km"]); inc,ok=incidence(sc,km,sys.argv[3]); out={"sc":sc,"km":km,"ok":ok,"inc":inc.astype(np.float16)}
    fade=np.clip((99-inc)/5,0,1)
    for k in z.files:
        if not k.isdigit(): continue
        a=np.nan_to_num(z[k]); g=under(a,inc,ok); b=np.where(ok&(a!=0),a-g,0); n=ok&(inc>91)&(inc<97)
        print(k,"dusk before",np.median(a[n]).round(5),"after",np.median(b[n]).round(5),"taken off the day side",np.median(g[ok&(inc<70)]).round(5),"of",np.median(a[ok&(inc<70)]).round(4))
        out[k]=(np.clip(b,0,None)*fade).astype(np.float32)
    np.savez_compressed(sys.argv[2],**out)
