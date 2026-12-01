"""Compare area and perimeter laws on the same Wilson-loop data."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit

def fit_law(n, w, sigma, law):
    x = n*n if law=="area" else 4*n
    def model(x,a,b):
        return a*np.exp(-b*x)
    params,cov=curve_fit(model,x,w,sigma=sigma,absolute_sigma=True,
                         p0=(max(float(w.max()),1e-6),0.05),
                         bounds=([0,0],[np.inf,np.inf]),maxfev=20000)
    residual=(w-model(x,*params))/sigma
    chi2=float(residual@residual)
    return {"A":float(params[0]),"B":float(params[1]),
            "A_se":float(np.sqrt(cov[0,0])),"B_se":float(np.sqrt(cov[1,1])),
            "chi2_diagonal":chi2,"dof":len(n)-2}

def load_data(path,min_n,max_n):
    d=np.loadtxt(path,ndmin=2)
    if d.shape[1]!=3 or not np.isfinite(d).all():
        raise ValueError("Expected finite columns: loop size, mean, standard error")
    if np.any(d[:,0]<=0) or np.any(d[:,0]!=np.round(d[:,0])) or len(np.unique(d[:,0]))!=len(d):
        raise ValueError("Loop sizes must be unique positive integers")
    selected=(d[:,0]>=min_n)&(d[:,0]<=max_n)&(d[:,2]>0)
    if np.count_nonzero(selected)<3:
        raise ValueError("Need at least three loop sizes with positive errors")
    return d[selected],d[~selected,0].tolist()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data",type=Path)
    parser.add_argument("--min-size",type=int,default=1)
    parser.add_argument("--max-size",type=int,default=10**9)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    d,excluded=load_data(args.data,args.min_size,args.max_size)
    n,w,sigma=d.T
    results={law:fit_law(n,w,sigma,law) for law in ("area","perimeter")}
    report={"fits":results,"included_sizes":n.tolist(),"excluded_sizes":excluded,
            "warning":"Diagonal weighted fit only. Input errors may be naive; overlapping loops and MC correlations are not accounted for. Chi-square is descriptive, not a calibrated model-selection statistic."}
    args.output.mkdir(parents=True,exist_ok=True)
    (args.output/"fits.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7,4.5),constrained_layout=True)
    ax.errorbar(n,w,yerr=sigma,fmt="o",capsize=3,label="Input means and errors")
    grid=np.linspace(n.min(),n.max(),300)
    for law,r in results.items():
        x=grid**2 if law=="area" else 4*grid
        ax.plot(grid,r["A"]*np.exp(-r["B"]*x),label=f"{law.capitalize()} law")
    ax.set(xlabel="Square loop side n",ylabel="Mean Wilson loop",title="Diagonal weighted fits")
    ax.legend()
    fig.savefig(args.output/"wilson_fits.png",dpi=180)
    plt.close(fig)
    print(report["warning"])

if __name__=="__main__":
    main()
