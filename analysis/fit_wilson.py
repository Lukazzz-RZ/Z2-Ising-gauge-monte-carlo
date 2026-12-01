"""Compare area and perimeter laws on the same Wilson-loop data."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit
from scipy.linalg import cholesky, solve_triangular

def fit_law(n, w, sigma, law):
    x = n*n if law=="area" else 4*n
    def model(x,a,b):
        return a*np.exp(-b*x)
    params,cov=curve_fit(model,x,w,sigma=sigma,absolute_sigma=True,
                         p0=(max(float(w.max()),1e-6),0.05),
                         bounds=([0,0],[np.inf,np.inf]),maxfev=20000)
    raw=w-model(x,*params)
    correlated=np.ndim(sigma)==2
    residual=solve_triangular(cholesky(sigma,lower=True),raw,lower=True) if correlated else raw/sigma
    chi2=float(residual@residual)
    return {"A":float(params[0]),"B":float(params[1]),
            "A_se":float(np.sqrt(cov[0,0])),"B_se":float(np.sqrt(cov[1,1])),
            ("chi2_correlated" if correlated else "chi2_diagonal"):chi2,"dof":len(n)-2}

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

def select_covariance(path, selected):
    with np.load(path,allow_pickle=False) as archive:
        sizes=archive["sizes"]
        mean=archive["mean"]
        cov=archive["covariance"]
    if cov.shape!=(len(sizes),len(sizes)) or not np.isfinite(cov).all() or len(np.unique(sizes))!=len(sizes):
        raise ValueError("Invalid covariance archive")
    if not np.allclose(cov,cov.T,rtol=1e-10,atol=1e-15):
        raise ValueError("Covariance must be symmetric")
    index={float(n):i for i,n in enumerate(sizes)}
    try:
        chosen=[index[float(n)] for n in selected[:,0]]
    except KeyError as exc:
        raise ValueError("Covariance missing a selected loop size") from exc
    sub=cov[np.ix_(chosen,chosen)]
    if not np.allclose(mean[chosen],selected[:,1],rtol=1e-10,atol=1e-14) or not np.allclose(np.sqrt(np.maximum(np.diag(sub),0)),selected[:,2],rtol=1e-10,atol=1e-14):
        raise ValueError("Covariance archive does not match the selected means and errors")
    condition=float(np.linalg.cond(sub))
    if not np.isfinite(condition) or condition>1e10:
        raise ValueError("Covariance is ill-conditioned: use more independent blocks or fewer loop sizes")
    try:
        cholesky(sub,lower=True)
    except np.linalg.LinAlgError as exc:
        raise ValueError("Covariance is not positive definite") from exc
    return sub,condition

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data",type=Path)
    parser.add_argument("--min-size",type=int,default=1)
    parser.add_argument("--max-size",type=int,default=10**9)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--covariance",type=Path,help="Matching covariance.npz from block_wilson.py")
    args=parser.parse_args()
    d,excluded=load_data(args.data,args.min_size,args.max_size)
    n,w,sigma=d.T
    weights,condition=select_covariance(args.covariance,d) if args.covariance else (sigma,None)
    results={law:fit_law(n,w,weights,law) for law in ("area","perimeter")}
    report={"fits":results,"included_sizes":n.tolist(),"excluded_sizes":excluded,
            "covariance_condition":condition,"warning":("Full estimated covariance used. Check block independence and fit-window stability; chi-square is descriptive." if args.covariance else "Diagonal weighted fit only. Input errors may be naive; overlapping loops and MC correlations are not accounted for. Chi-square is descriptive.")}
    args.output.mkdir(parents=True,exist_ok=True)
    (args.output/"fits.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7,4.5),constrained_layout=True)
    ax.errorbar(n,w,yerr=sigma,fmt="o",capsize=3,label="Input means and errors")
    grid=np.linspace(n.min(),n.max(),300)
    for law,r in results.items():
        x=grid**2 if law=="area" else 4*grid
        ax.plot(grid,r["A"]*np.exp(-r["B"]*x),label=f"{law.capitalize()} law")
    ax.set(xlabel="Square loop side n",ylabel="Mean Wilson loop",title="Correlated weighted fits" if args.covariance else "Diagonal weighted fits")
    ax.legend()
    fig.savefig(args.output/"wilson_fits.png",dpi=180)
    plt.close(fig)
    print(report["warning"])

if __name__=="__main__":
    main()
