# lays the sharp gray NAC mosaic under the flyby color: python sharp.py color.npz nac.npz out.jpg
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from present import *
from scipy.ndimage import map_coordinates
z=np.load(sys.argv[1]); n=np.load(sys.argv[2]); N=n["nac"].shape[0]; k=float(n["km"])/float(z["km"]); x=(np.arange(N)+.5-N/2)*k+z["749"].shape[0]/2-.5; g=np.meshgrid(x,x,indexing="ij")
r=np.where(n["nac"]>0,n["nac"]/np.maximum(n["ref"],1e-4),1); r=np.clip(np.where(n["ref"]>.004,r,1),.2,3); fade=np.clip((95.5-map_coordinates(z["inc"].astype(np.float32),g,order=1,mode="nearest"))/4,0,1); ok=n["ok"]
L={c:map_coordinates(z[c],g,order=1)*r*fade for c in ("433","749","996")}; E=encode(L,list(L),ok); C={"996":(1,0,0),"749":(0,1,0),"433":(0,0,1)}; t="Mercury from MESSENGER, October 6, 2008, sharp version"
P=[render(E,C,b,.6,60,2.5) for b in (1,25,50,75)]; P[0].save(sys.argv[3],quality=93); strip(P,t,sys.argv[3].replace("mercury-mosaics/","mercury-mosaics/black-point-strips/")); print(P[0].size,"sharp cover",round(float(((n["nac"]>0)&ok).sum()/ok.sum()),3))
a=P[0]; im=Image.new("RGB",(1900,1900)); im.paste(a.resize((950,950)),(0,0)); W=a.width
for i,p in enumerate([(.28,.55),(.55,.55),(.7,.2)]): im.paste(a.crop((int(W*p[0]),int(W*p[1]),int(W*p[0])+940,int(W*p[1])+940)),[(950,0),(0,950),(950,950)][i])
im.save(os.environ["MERCURY_WORK"]+"/look.jpg",quality=92)
