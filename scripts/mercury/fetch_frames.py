import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import frames_index as fb,get as fetch,concurrent.futures as c,time
def rows(seqs): return [r for r in fb.load() if r["seq"] in seqs and "_IF_" in r["pid"]]
if __name__=="__main__":
    w=int(sys.argv[1]); R=rows(sys.argv[2:]); t=time.time()
    with c.ThreadPoolExecutor(w) as ex: o=list(ex.map(lambda r:fetch.get(f"msgrmds_2001/{r['path']}{r['file']}",os.environ["MERCURY_WORK"]+"/fr"),R))
    print(len(R),sum(x is not None for x in o),round(time.time()-t))
