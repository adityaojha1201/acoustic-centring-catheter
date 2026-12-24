import csv, sys, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d=sys.argv[1]; r=list(csv.DictReader(open(f"{d}/focusing_grid.csv")))
names=["TheraSphere glass 25um","SIR-Spheres resin 20um","SIR-Spheres resin 32um","SIR-Spheres resin 60um"]
Es=["10","50","100","200"]; Qs=["1","2","5","10","20"]
fig,ax=plt.subplots(1,4,figsize=(13,3.4),sharey=True)
for i,n in enumerate(names):
    M=np.array([[float(next(x['pct_within_25um'] for x in r if x['sphere']==n and x['E_J_m3']==E and x['Q_ml_min']==Q and x['L_mm']=='10.0')) for Q in Qs] for E in Es])
    im=ax[i].imshow(M,cmap="Greys",vmin=0,vmax=100,origin="lower",aspect="auto")
    for a in range(len(Es)):
        for b in range(len(Qs)):
            ax[i].text(b,a,f"{M[a,b]:.0f}",ha="center",va="center",color="white" if M[a,b]>55 else "black",fontsize=8)
    ax[i].set_xticks(range(len(Qs))); ax[i].set_xticklabels(Qs); ax[i].set_title(n.replace(" ","\n",1),fontsize=9)
    ax[i].set_xlabel("Injection rate (mL/min)")
ax[0].set_yticks(range(len(Es))); ax[0].set_yticklabels([f"{e} J/m³" for e in Es]); ax[0].set_ylabel("Acoustic energy density")
fig.colorbar(im,ax=ax,label="% of spheres within 25 µm of lumen centre at exit",shrink=0.9)
fig.suptitle("Acoustic focusing in a 0.021-inch microcatheter tip (1.39 MHz half-wave, 10 mm active length)",fontsize=10,y=1.08)
fig.savefig(f"{d}/Figure_focusing_map.png",dpi=300,bbox_inches="tight")
