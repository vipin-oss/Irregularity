"""Compute numerical summary and portable figures from saved Paper 3 CSVs."""
from pathlib import Path
import csv,json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
HERE=Path(__file__).resolve().parent;OUT=HERE/"out"
NAMES=("parabolic","triangular","elliptic")

def read(name):
    return list(csv.DictReader((OUT/name).open()))
def a(rows,key):
    return np.array([float(r[key]) for r in rows])
def main():
    pilot=read("pilot.csv")
    extra=read("sensitivity_extra.csv")
    summary={"pilot_rows":len(pilot),"extra_rows":len(extra),
             "max_reciprocity":max(a(pilot+extra,"reciprocity")),
             "max_flux_closure":max(abs(float(r["flux_closure"])) for r in pilot if r["flux_closure"]),
             "max_flux_vs_deficit":max(abs(float(r["direct"])-float(r["deficit"])) for r in pilot if r["direct"])}
    allrows=pilot+extra
    summary["sensitivity"]={}
    for n in NAMES:
        summary["sensitivity"][n]={}
        for sl in (4.,9.915,24.):
            rows=[r for r in allrows if r["shape"]==n and float(r["width"])==sl]
            summary["sensitivity"][n][str(sl)]={"range":float(np.ptp(a(rows,"partner"))),
                  "minimum":float(min(a(rows,"partner"))),"maximum":float(max(a(rows,"partner")))}
    fig,ax=plt.subplots(1,2,figsize=(10,4))
    for sl in (4.,9.915,24.):
        z=sorted([r for r in allrows if r["shape"]=="elliptic" and float(r["width"])==sl
                  and r["p"]=="5" and r["epu"]=="2.0" and r["Ls"]=="3.0" and r["margin"]=="1.0"],key=lambda r:int(r["grade"]))
        ax[0].plot(a(z,"grade"),a(z,"partner"),"o-",label=f"{sl:g}")
        ax[1].semilogy(a(z,"grade"),a(z,"geometry_error"),"o-",label=f"{sl:g}")
    ax[0].set(xlabel="Edge grading levels",ylabel="Partner power")
    ax[1].set(xlabel="Edge grading levels",ylabel="Maximum sampled geometry error / h")
    ax[1].legend(title="Width / wavelength");fig.tight_layout();fig.savefig(OUT/"edge_refinement.svg");plt.close(fig)
    if (OUT/"sweep.csv").exists():
        rows=read("sweep.csv")
        summary["sweep_rows"]=len(rows)
        ext={};phase_rates={};h2={}
        fig,ax=plt.subplots(2,2,figsize=(11,8))
        for n in NAMES:
            z=[r for r in rows if r["shape"]==n]
            if not z:continue
            x=a(z,"width");y=a(z,"partner");phase=a(z,"phase")
            phase_rates[n]=float(np.mean(phase/x))
            ext[n]={}
            for k,ix in (("max",find_peaks(y)[0]),("min",find_peaks(-y)[0])):
                ext[n][k]=[{"width":float(x[i]),"phase":float(phase[i]),"power":float(y[i])} for i in ix]
            ax[0,0].plot(x,y,"o-",ms=3,label=n);ax[0,1].plot(phase,y,"o-",ms=3,label=n)
            ax[1,0].plot(x,abs(a(z,"reduced")-y),label=n)
            if n!="elliptic":
                ax[1,1].plot(x,a(z,"edge_apex"),label=n+" jumps")
                ax[1,1].plot(x,a(z,"first"),"--",label=n+" first order")
                w=x>=30
                if w.any():
                    h2[n]={"count":int(w.sum()),"median_edge_only_vs_first":float(np.median(abs(a(z,"edge")[w]-a(z,"first")[w]))),
                           "median_edge_apex_vs_first":float(np.median(abs(a(z,"edge_apex")[w]-a(z,"first")[w]))),
                           "median_edge_apex_vs_sem":float(np.median(abs(a(z,"edge_apex")[w]-y[w]))),
                           "median_reduced_vs_sem":float(np.median(abs(a(z,"reduced")[w]-y[w])))}
        ax[0,0].set(xlabel="Width / reference wavelength",ylabel="Partner power");ax[0,1].set(xlabel="Accumulated phase (rad)",ylabel="Partner power")
        ax[1,0].set(xlabel="Width / reference wavelength",ylabel="Absolute reduced-model power error")
        ax[1,1].set(xlabel="Width / reference wavelength",ylabel="Unclipped perturbation power",yscale="log")
        for p in ax.flat:p.legend(fontsize=8)
        fig.tight_layout();fig.savefig(OUT/"comparison.svg");plt.close(fig)
        summary.update(extrema=ext,phase_rates=phase_rates,H2=h2)
        if len(ext)==3:
            h1={}
            for kind in ("max","min"):
                count=min(len(ext[n][kind]) for n in NAMES)
                metrics=[]
                for i in range(count):
                    q=[ext[n][kind][i] for n in NAMES]
                    metrics.append(dict(width_spread_period=float(np.ptp([v["width"] for v in q])*phase_rates["parabolic"]/(2*np.pi)),
                                        phase_spread_period=float(np.ptp([v["phase"] for v in q])/(2*np.pi)),
                                        power_spread=float(np.ptp([v["power"] for v in q]))))
                h1[kind]=dict(counts={n:len(ext[n][kind]) for n in NAMES},paired=metrics)
            summary["H1"]=h1
    if (OUT/"matched.csv").exists():
        rows=read("matched.csv");summary["matched"]={}
        for m in ("area","phase"):
            summary["matched"][m]={}
            for ref in sorted(set(float(r["reference_width"]) for r in rows)):
                z=[r for r in rows if r["match"]==m and float(r["reference_width"])==ref]
                if len(z)==3:
                    summary["matched"][m][str(ref)]={"power_spread":float(np.ptp(a(z,"partner"))),
                       "area_spread":float(np.ptp(a(z,"area"))),"phase_spread":float(np.ptp(a(z,"phase"))),
                       "values":{r["shape"]:float(r["partner"]) for r in z}}
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))
if __name__=="__main__":main()
