"""Plot a thermalization record without a graphical file picker."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    d=np.loadtxt(args.data,ndmin=2)
    if d.shape[1]!=3 or not np.isfinite(d[:,:2]).all():
        raise ValueError("Expected MC step, energy, block energy change")
    fig,ax=plt.subplots(2,1,figsize=(7,5),sharex=True,constrained_layout=True)
    ax[0].plot(d[:,0],d[:,1])
    ax[0].set_ylabel("Lattice energy")
    finite=np.isfinite(d[:,2])
    ax[1].plot(d[finite,0],d[finite,2],".")
    ax[1].axhline(0,color="gray",linewidth=0.8)
    ax[1].set(xlabel="Monte Carlo step",ylabel="Mean energy change")
    args.output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(args.output,dpi=180)
    plt.close(fig)

if __name__=="__main__":
    main()
