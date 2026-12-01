"""Generate and summarize short finite-volume plaquette scans."""
import argparse
import csv
from pathlib import Path
import subprocess
import numpy as np

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable",type=Path)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    rows=[]
    for beta in (.72,.75,.7614133,.775,.80):
        for start,seed in (("hot",12345),("cold",23456)):
            path=a.output/f"beta{beta:g}_{start}.csv"
            with path.open("w") as f:
                subprocess.run([str(a.executable.resolve()),str(beta),str(seed),start],stdout=f,check=True)
            data=np.genfromtxt(path,delimiter=",",names=True,dtype=None,encoding="utf-8")
            x=data["plaquette"]
            L=int(data["L"][0])
            blocks=x.reshape(-1,32)
            mean=x.mean()
            se=blocks.mean(axis=1).std(ddof=1)/np.sqrt(len(blocks))
            # C/V = beta^2 Var(H)/V for H=-3V p.
            cv=9*beta**2*L**3*x.var(ddof=1)
            rows.append(dict(L=L,beta=beta,start=start,seed=seed,plaquette_mean=mean,
                             blocked_se=se,blocks=len(blocks),specific_heat_per_site=cv))
    with (a.output/"summary.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(6,4),constrained_layout=True)
    for start in ("hot","cold"):
        r=[v for v in rows if v["start"]==start]
        ax.errorbar([v["beta"] for v in r],[v["plaquette_mean"] for v in r],
                    yerr=[v["blocked_se"] for v in r],marker="o",label=start)
    ax.axvline(.7614133,ls="--",color="gray",label="Literature critical coupling")
    ax.set(xlabel="Gauge coupling beta",ylabel="Mean plaquette",title=f"Pilot scan, L={L}")
    ax.legend()
    fig.savefig(a.output/"plaquette.svg")
    plt.close(fig)

if __name__=="__main__":
    main()
