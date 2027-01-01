# fetches the filter bands of regional mosaics: python rtm.py PRODUCT...
import os
import sys,csv,importlib.util as u,numpy as np,os,re,concurrent.futures as c,time
sp=u.spec_from_file_location('ff',os.path.join(os.path.dirname(os.path.abspath(__file__)),'fetch.py')); f=u.module_from_spec(sp); sp.loader.exec_module(f)
R={r[3].strip():[x.strip() for x in r] for r in csv.reader(open(os.environ['MERCURY_WORK']+'/idx/8001_INDEX.TAB'))}
W={"W08":"433 480 559 629 749 828 899 996".split(),"W11":"433 480 559 629 699 749 828 899 947 996 1013".split(),"W03":"433 749 996".split()}
def one(p):
    o=f"{os.environ["MERCURY_WORK"]}/rtm/{p}.npz"
    if os.path.exists(o): return
    r=R[p]; h,w=int(r[9]),int(r[10]); k=W[p[9:12]]; t=time.time(); d=np.frombuffer(f.get("msgrmds_8001/"+r[1]+p+".IMG",h*w*4*len(k)),"<f4").reshape(len(k),h,w); a=np.where((d>0)&(d<1),d,0).astype(np.float32); ok=(a>0).all(0); np.savez(o,ok=ok,km=float(r[15])/1000,**{n:x for n,x in zip(k,a)}); print(p,a.shape,round(ok.mean(),3),[round(float(np.median(x[ok])),4) for x in a],round(time.time()-t),"s",flush=True)
with c.ThreadPoolExecutor(3) as ex: list(ex.map(one,sys.argv[1:]))
