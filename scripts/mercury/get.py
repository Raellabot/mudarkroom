# fetch archive files with at most three tries each: python fetch.py outdir path...
import os
import concurrent.futures, os, sys, time, urllib.request
B="https://planetarydata.jpl.nasa.gov/img/data/messenger/"
def get(p,out,name=None):
    f=os.path.join(out,name or os.path.basename(p))
    if os.path.exists(f): return f
    for t in range(3):
        try:
            with urllib.request.urlopen(B+p,timeout=60) as r: d=r.read(); n=r.headers.get("Content-Length")
            if n and len(d)!=int(n): raise IOError("short")
            open(f+".part","wb").write(d); os.rename(f+".part",f); return f
        except Exception as e:
            err=e; time.sleep(2*(t+1))
    print("FAILED",p,err,flush=True); return None
def many(ps,out,w=5):
    os.makedirs(out,exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(w) as ex: return list(ex.map(lambda p:get(p,out),ps))
if __name__=="__main__": many(sys.argv[2:],sys.argv[1])
