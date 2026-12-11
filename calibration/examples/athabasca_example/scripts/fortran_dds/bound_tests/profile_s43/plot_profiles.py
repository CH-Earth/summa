"""Profile pilot figure. Usage (in the folder with profile_results.csv): python plot_profiles.py
Writes Athabasca_profile_pilot_s43.png."""
import csv, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R=list(csv.DictReader(open("profile_results.csv")))
base=float(R[0]["kge"]); th=[(float(r["profile_value"]),float(r["kge"])) for r in R if r["profile"]=="theta_sat"]
sh=[(float(r["profile_value"]),float(r["kge"])) for r in R if r["profile"]=="routingGammaShape"]
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#999","xtick.color":"#666","ytick.color":"#666","axes.labelcolor":"#191919"})
fig,(a,b)=plt.subplots(1,2,figsize=(10,3.8),gridspec_kw={"wspace":.28})
for ax,d,c,lo,xl,title,sub in [(a,th,"#00b894",0.39,"theta_sat (–)","(a) theta_sat","Nov lower bound 0.39"),
                               (b,sh,"#f47230",2.0,"routingGammaShape (–), mean delay fixed at 9.65 d","(b) routingGammaShape","Nov lower bound 2.0")]:
    x,y=zip(*d)
    ax.axvspan(min(x)-1,lo,color="#f3f3f3",zorder=0)
    ax.axhline(base,color="#999",lw=1,ls="--",zorder=1)
    ax.plot(x,y,color=c,lw=2,zorder=2); ax.scatter(x,y,s=40,color=c,edgecolor="white",lw=1.5,zorder=3)
    i=max(range(len(y)),key=lambda k:y[k]); ax.annotate(f"{y[i]:.3f}",(x[i],y[i]),xytext=(6,6),textcoords="offset points",fontsize=8.5)
    ax.set_xlim(min(x)-(max(x)-min(x))*.04,max(x)+(max(x)-min(x))*.04); ax.set_xlabel(xl); ax.grid(axis="y",color="#eee")
    ax.set_title(title,loc="left",fontsize=10)
a.set_ylabel("KGE, 2016–2019"); a.set_ylim(.43,.92); b.set_ylim(.84,.906)
a.text(0.352,0.47,"outside Nov range",fontsize=8,color="#666"); b.text(1.03,0.843+0.002,"outside Nov range",fontsize=8,color="#666")
a.text(0.64,base+.008,f"baseline {base:.3f}",fontsize=8,color="#666",ha="right"); b.text(4.95,base+.0015,f"baseline {base:.3f}",fontsize=8,color="#666",ha="right")
fig.savefig("Athabasca_profile_pilot_s43.png",dpi=160,bbox_inches="tight")
