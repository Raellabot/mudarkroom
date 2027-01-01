# writes the finished pictures, the near-to-eye versions and the black-point strips: python finish.py NAME
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from present import *
from mos import grid
OUT="/mnt/project-files/cosmic-darkroom/mercury-mosaics/"; R,G,B=(1,0,0),(0,1,0),(0,0,1)
S={ # name: stack, title, saturation, black
 "mercury-flyby-1":("m1t.npz","Mercury from MESSENGER, January 14, 2008",2.5),"mercury-flyby-2":("m2t.npz","Mercury from MESSENGER, October 6, 2008",2.5),
 "mercury-globe-caloris-side":("P150.npz","Mercury color globe, Caloris side",2.0),"mercury-globe-kuiper-side":("P330.npz","Mercury color globe, Kuiper side",2.0),
 "mercury-globe-60-east":("P60.npz","Mercury color globe, centered on 60 degrees east",2.0),"mercury-globe-240-east":("P240.npz","Mercury color globe, centered on 240 degrees east",2.0),
 "caloris-basin":("cal3.npz","Caloris basin, Mercury",1.8),"kuiper-crater":("rtm/MDIS_RTM_W08_000525_0708128_1_crop.npz","Kuiper crater, Mercury",1.8),
 "bartok-crater":("rtm/MDIS_RTM_W11_006647_4134437_1_crop.npz","Bartók crater, Mercury",1.8),"picasso-crater":("rtm/MDIS_RTM_W11_006350_4480580_1_crop.npz","Picasso crater, Mercury",1.8),"degas-crater":("rtm/MDIS_RTM_W08_005749_5002822_1_crop.npz","Degas crater, Mercury",1.8)}
os.makedirs(OUT+"black-point-strips",exist_ok=True); os.makedirs(OUT+"near-to-eye",exist_ok=True)
for n in sys.argv[1:]:
    f,title,sat=S[n]; z=np.load(os.environ["MERCURY_WORK"]+"/"+f); z={k:z[k] for k in z.files}; ok=z["ok"]
    if "inc" in z: fade=np.clip((95.5-z["inc"].astype(np.float32))/4,0,1); z.update({k:z[k]*fade for k in z if k.isdigit()})
    E=encode(z,["433","749","996"],ok); C={"996":R,"749":G,"433":B}; P=[render(E,C,b,.6,60,sat) for b in (1,25,50,75)]; P[0].save(OUT+n+".jpg",quality=93); strip(P,title,OUT+f"black-point-strips/{n}.jpg")
    if "629" in z:
        # real brightness ratios between red, green and blue light are kept, so this is close to what an eye would see
        t=max(np.percentile(z[k][ok&(z[k]>0)],99.7) for k in ("629","559","480")); L={k:(np.nan_to_num(z[k])/t,{0:0,100:1}) for k in ("629","559","480")}; render(L,{"629":R,"559":G,"480":B},0,.8,60,1.0).save(OUT+f"near-to-eye/{n}.jpg",quality=93)
    print(n,P[0].size,[k for k in z if k.isdigit()],flush=True)
