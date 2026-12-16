# Saves MAST's color preview pictures for the Coalsack frEGG fields and SN 2023ono, with a time limit on each.
import os, sys, urllib.request
out = sys.argv[1]
os.makedirs(out, exist_ok=True)
names = ["hst_15208_%s_acs_wfc_total_jdnn%s_drc_color.jpg" % (v, v) for v in ["01", "02", "03", "04", "05", "06", "07", "08", "09", "10", "11", "12", "13", "14", "15", "16", "17", "18", "19", "20", "21", "22", "23", "24"]]
names += ["hst_17128_72_wfc3_uvis_total_if1z72_drc_color.jpg", "hst_17128_72_wfc3_ir_total_if1z72_drz_color.jpg", "hst_17410_72_wfc3_uvis_total_ifa372_drc_color.jpg", "hst_17128_72_wfc3_uvis_f555w_if1z72_drc.jpg"]
for n in names:
    u = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/" + n
    try:
        with urllib.request.urlopen(u, timeout=60) as r:
            d = r.read()
        if len(d) > 2000:
            open(os.path.join(out, n), "wb").write(d)
            print("ok", n, len(d), flush=True)
        else:
            print("small", n, len(d), flush=True)
    except Exception as e:
        print("failed", n, e, flush=True)
