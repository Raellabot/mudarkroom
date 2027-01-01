import os
import collections
F={"path":(17,13),"file":(33,22),"pid":(58,18),"phase":(106,20),"target":(129,20),"seq":(152,27),"t":(201,26),"inst":(300,8),"filt":(310,2),"wl":(313,6),"exp":(320,4),"fpt":(341,6),"bin":(386,1),"pbin":(397,1),"sub":(399,1),"slant":(605,13),"clat":(619,9),"clon":(629,9),"scale":(639,12),"sclat":(893,9),"sclon":(903,9),"alt":(913,16),"slat":(930,9),"slon":(940,9),"inc":(950,9),"phase_a":(960,9),"ema":(970,8),"max":(1019,18),"mean":(1038,19),"sat":(1077,6)}
def load(f=os.environ['MERCURY_WORK']+'/idx/flyby.tab'):
    s=open(f,newline='').read(); R=[]
    for i in range(0,len(s)-1083,1084):
        l=s[i:i+1084]; R.append({k:l[a-1:a-1+n].strip() for k,(a,n) in F.items()})
    return R
if __name__=="__main__":
    g=collections.OrderedDict()
    for r in load():
        if r["target"]=="MERCURY" : g.setdefault((r["t"][:10],r["seq"]),[]).append(r)
    for k,v in g.items():
        if k[0][:7] in("2008-01","2008-10","2009-09") and len(v)>3:
            print(*k,len(v),v[0]["t"][11:19],v[-1]["t"][11:19],v[0]["inst"],"filters",len({x["filt"] for x in v}),"km/px",v[0]["scale"],"alt",v[0]["alt"],"phase",v[0]["phase_a"],"bin",v[0]["bin"],v[0]["pbin"],v[0]["sub"],"sc",v[0]["sclat"],v[0]["sclon"])
