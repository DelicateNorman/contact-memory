"""Plot the finite-contact checks recorded in trace.jsonl."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from readout import local

rows = [json.loads(x)["output_excerpt"] for x in Path("trace.jsonl").read_text().splitlines()]
data, eig = {}, {}
for row in rows:
    if row[0].startswith("m ") and "kappa 1.0 N 12000" in row[0]:
        data[int(row[0].split()[1])] = [
            np.fromstring(x.split("[")[1].split("]")[0], sep=" ")[2:] for x in row[1:3]
        ]
    for x in row:
        if x.startswith("operator") and x.split()[2] == "5":
            eig[int(x.split()[1])] = list(map(float,x.split()[4:6]))
assert sorted(data) == [24,48,96] and sorted(eig) == [24,48,96,384]

fig, axes = plt.subplots(1,3,figsize=(11.5,4.9))
fig.subplots_adjust(left=.063, right=.981, bottom=.205, top=.748, wspace=.29)
navy, teal, rust = "#183953", "#02756b", "#b84918"
for k, (ax, title, val, low) in enumerate(zip(
        axes, ["Two-time covariance", "Variance", "Degree-one covariance"],
        [local(.5)+.5, local(1)+2, 3], [.32,1.45,2.22])):
    ax.set_title(title, size=12, weight="bold", loc="left", color=navy)
    ax.set_xscale("log",base=2)
    ax.set_xticks([24,48,96,192,384],labels=["24","48","96","192","384"])
    ax.set_xlim(18,515)
    ax.set_ylim(low,val+0.18*(val-low))
    ax.grid(axis="y", color="#e8edf2")
    ax.spines[["top","right","left"]].set_visible(False)
    ax.tick_params(axis="both", colors=navy, labelsize=9)
    ax.axhline(val, color=navy, linestyle="--", linewidth=1.3)
    ax.text(22,val+.03*(val-low),f"Limit  {val:.3f}",color=navy,fontsize=10)
    y, e = np.array([data[x] for x in sorted(data)])[:,:,k].T
    sim = ax.errorbar(np.array(sorted(data))*.965,y,yerr=e,fmt="o",color=teal,capsize=4)
    if k<2:
        target, = ax.plot(np.array(sorted(eig))*1.035,[eig[x][k] for x in sorted(eig)],
                          "D",markersize=5,color=rust)
    ax.set_xlabel("Inverse patch scale   1/h",color=navy,labelpad=8)
fig.text(.055,.908,"Charge fluctuations for a rotating sphere",color=navy,weight="bold",size=18)
fig.text(.055,.845,"Rotational parameter κ = 1     /     Observation times 0.5 and 1     /     Smaller contact patches to the right",size=11,color=navy)
fig.legend([sim,target],["12,000 trajectories ± 1 batch SE","Cap integral (leading eigenmode)"],
           loc="lower center",ncol=2,frameon=False,fontsize=10)
fig.savefig("comparison.png",dpi=160)
