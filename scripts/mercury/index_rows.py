import os
import sys,time,urllib.request
U="https://planetarydata.jpl.nasa.gov/img/data/messenger/msgrmds_2001/INDEX/CUMINDEX.TAB"; L=1084
def rows(a,n):
    for t in range(3):
        try:
            r=urllib.request.Request(U,headers={"Range":f"bytes={a*L}-{(a+n)*L-1}"}); return urllib.request.urlopen(r,timeout=25).read().decode("latin1")
        except Exception as e: err=e
    raise err
def t(i): return rows(i,1)[200:219]
def find(d,lo=0,hi=694231):
    while hi-lo>1:
        m=(lo+hi)//2; x=t(m)
        if x<d: lo=m
        else: hi=m
    return hi
if __name__=="__main__":
    t0=time.time()
    for i in (0,5000,15000,30000,60000): print(i,t(i),round(time.time()-t0,1),flush=True)
