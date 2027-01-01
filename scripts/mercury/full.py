# full-disk color mosaic: python full.py SEQ KM out.npz
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mos import *
import itertools
SEQ,KM,OUT=sys.argv[1],float(sys.argv[2]),sys.argv[3]
def jac(c,G,wt):
    # camera pixels per output pixel near the middle of the part a frame covers
    yy,xx=np.nonzero(wt>0.5); i,j=int(np.median(yy)),int(np.median(xx)); S,L=c.px(G[[i,i,i+1],[j,j+1,j]])
    return np.array([[S[1]-S[0],S[2]-S[0]],[L[1]-L[0],L[2]-L[0]]])
def solve(n,pairs,anchor=1e-2):
    # least squares offsets or log gains per frame from pair differences
    A,b=[],[]
    for i,j,v,w in pairs:
        r=np.zeros(n); r[i],r[j]=w,-w; A.append(r); b.append(np.multiply(w,v))
    A.append(np.full(n,1.0)); b.append(np.zeros_like(b[0]))
    return np.linalg.lstsq(np.vstack([A,anchor*np.eye(n)]),np.vstack([np.array(b).reshape(len(b),-1),np.zeros((n,np.size(b[0])))]),rcond=None)[0]
def pairs(P):
    o=[]
    for i,j in itertools.combinations(range(len(P)),2):
        q=shift(P[i][0],P[i][1]>0,P[j][0],P[j][1]>0)
        if q and q[3]>15000 and q[2]>0.5: o.append((i,j,(q[0],q[1]),min(1,q[3]/2e5)*q[2]))
    return o
def gains(P):
    o=[]
    for i,j in itertools.combinations(range(len(P)),2):
        m=(P[i][1]>0.02)&(P[j][1]>0.02)&(P[i][0]>0.015)&(P[j][0]>0.015)
        if m.sum()>15000: o.append((i,j,np.median(np.log(P[i][0][m]/P[j][0][m])),min(1,m.sum()/2e5)))
    return np.exp(-solve(len(P),o)[:,0]),o
def blend(P,g):
    s_=sum(np.nan_to_num(a)*k*w**2 for (a,w),k in zip(P,g)); w_=sum(w**2 for _,w in P); return np.where(w_>0,s_/np.maximum(w_,1e-9),np.nan).astype(np.float32)
def one(a):
    f,rs,cs,A=a
    for it in range(2):
        for k,(x,c) in enumerate(zip(A,cs)):
            p=project(x,c,G,ok,300); q=shift(p[0],p[1]>0,P7[k][0],P7[k][1]>0)
            if q and q[2]>0.5: d=jac(c,G,p[1])@np.array([q[1],q[0]]); c.ds+=d[0]; c.dl+=d[1]
            else: print("no match",f,k,q)
    P=[project(x,c,G,ok,300) for x,c in zip(A,cs)]
    res=[shift(p[0],p[1]>0,P7[k][0],P7[k][1]>0) for k,p in enumerate(P)]; g,_=gains(P)
    print(f,"left px",max(max(abs(r[0]),abs(r[1])) for r in res if r).__round__(3),"lowest match",round(min(r[2] for r in res if r),3),"gains",np.round(g,3),flush=True)
    return f,blend(P,g)
geo.furnish(True); R=load(SEQ); by={}
for r in R: by.setdefault(r["filt"],[]).append(r)
r7=by["7"]; c7=[cam(r) for r in r7]; A7=[geo.read(D+r["file"])[0] for r in r7]
G,ok=grid(c7[0].sc,KM)
for it in range(3):
    P7=[project(a,c,G,ok,300) for a,c in zip(A7,c7)]; pr=pairs(P7); o=solve(len(c7),pr)
    print("pass",it,"pairs",len(pr),"mean offset",np.round(np.mean([np.hypot(*p[2]) for p in pr]),3),"corrections",np.round(np.abs(o).max(),3),flush=True)
    if it<2:
        for c,p,v in zip(c7,P7,o): d=jac(c,G,p[1])@np.array([v[1],v[0]]); c.ds+=d[0]; c.dl+=d[1]
if __name__=="__main__":
    print("uncovered",(ok&(sum(w for _,w in P7)==0)).sum(),"of",ok.sum())
    jobs=[(f,rs,[cam(r) for r in rs],[geo.read(D+r["file"])[0] for r in rs]) for f,rs in by.items() if f!="7"]
    g,_=gains(P7); out={"749":blend(P7,g)}
    with mp.get_context("fork").Pool(4) as p:
        for f,b in p.imap_unordered(one,jobs): out[str(round(float(by[f][0]["wl"])))]=b
    np.savez_compressed(OUT,ok=ok,km=KM,sc=c7[0].sc,**out); print(ok.shape,list(out))
