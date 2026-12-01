"""Estimate Wilson-loop means and their joint covariance from configuration rows."""
import argparse
import json
from pathlib import Path
import numpy as np

def load_configs(path):
    columns=None
    with Path(path).open() as f:
        for line in f:
            if not line.startswith("#"):
                break
            if line.startswith("# columns:"):
                columns=line.split(":")[1].split()
    if not columns or columns[0]!="config":
        raise ValueError("Missing configuration column header")
    sizes=np.array([int(x[1:]) for x in columns[1:] if x.startswith("W")])
    data=np.loadtxt(path,ndmin=2)
    if len(sizes)!=len(columns)-1 or data.shape[1]!=len(columns) or not np.isfinite(data).all():
        raise ValueError("Invalid configuration file")
    if np.any(np.diff(data[:,0])!=1) or np.any(np.abs(data[:,1:])>1+1e-12):
        raise ValueError("Expected consecutive configurations and Wilson means in [-1,1]")
    if np.any(sizes<=0) or len(np.unique(sizes))!=len(sizes):
        raise ValueError("Invalid Wilson loop sizes")
    return sizes,data[:,1:]

def blocked_covariance(values,block_size):
    """Mean and estimated covariance of the mean using equal contiguous blocks."""
    if block_size<1:
        raise ValueError("Block size must be positive")
    k=len(values)//block_size
    if k<2:
        raise ValueError("At least two complete blocks required")
    n=k*block_size
    blocks=values[:n].reshape(k,block_size,values.shape[1]).mean(axis=1)
    cov=np.atleast_2d(np.cov(blocks,rowvar=False,ddof=1))/k
    return blocks.mean(axis=0),cov,k,n

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("--block-size",type=int,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    sizes,values=load_configs(args.data)
    mean,cov,k,n=blocked_covariance(values,args.block_size)
    se=np.sqrt(np.maximum(np.diag(cov),0))
    warnings=["Block covariance assumes blocks are approximately independent. Inspect the blocking plot before selecting a block size."]
    if k<20:
        warnings.append("Fewer than 20 blocks; errors may be unstable.")
    if k<=len(sizes):
        warnings.append("Covariance is rank deficient by construction; do not invert it directly.")
    if n<len(values):
        warnings.append(f"Discarded {len(values)-n} trailing configurations.")
    args.output.mkdir(parents=True,exist_ok=True)
    np.savetxt(args.output/"wilson_blocked.txt",np.column_stack((sizes,mean,se)),header="loop_size mean blocked_SE",fmt=["%d","%.15g","%.15g"])
    np.savez(args.output/"covariance.npz",sizes=sizes,mean=mean,covariance=cov)
    report={"block_size":args.block_size,"blocks":k,"used_configurations":n,
            "total_configurations":len(values),"warnings":warnings}
    (args.output/"blocking.json").write_text(json.dumps(report,indent=2)+"\n")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7,4.5),constrained_layout=True)
    candidates=[2**i for i in range(len(values).bit_length()) if len(values)//2**i>=8]
    for j in range(min(4,len(sizes))):
        errors=[np.sqrt(max(blocked_covariance(values,b)[1][j,j],0)) for b in candidates]
        if candidates: ax.plot(candidates,errors,marker="o",label=f"n={sizes[j]}")
    if candidates: ax.legend()
    ax.set(xscale="log",xlabel="Block size (configurations)",ylabel="Blocked standard error")
    fig.savefig(args.output/"blocking.png",dpi=180)
    plt.close(fig)
    for warning in warnings: print("Warning:",warning)

if __name__=="__main__":
    main()
