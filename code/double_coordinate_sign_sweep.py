#!/usr/bin/env python3
"""Double-precision sensitivity audit for the extreme high-SAM physical eigenvalue.

Uses the archived physiological methionine continuation checkpoint and the released
model core. It does NOT determine the sign by itself; it records sensitivity to
complex-step size and to exact coordinate choices for eliminating conserved pools.
The independent multiprecision calculation is in high_sam_tail_sign_audit.py.
"""
from pathlib import Path
import itertools, json, sys
import numpy as np
import pandas as pd
from scipy.linalg import eig, null_space

HERE = Path(__file__).resolve().parent
CODE = HERE / "release_code"
sys.path.insert(0, str(CODE))
import step3_core as core
import substrate_input_core as sic

idx=core.idx; N=len(core.M.state)
df=pd.read_csv(HERE/"inputs"/"methionine_palc_physiological_fullstate.csv")
r=df.iloc[-1]
y=np.array([float(r[f"x_{n}"]) for n in core.M.state])
mu=float(r.mu)

# Current orthonormal projection, varying complex-step h.
C=np.zeros((len(core.INV),N))
for i,names in enumerate(core.INV.values()):
    for n in names: C[i,idx[n]]=1.0
Q=null_space(C)
h_rows=[]
for h in [1e-16,1e-20,1e-25,1e-30,1e-40,1e-60,1e-100]:
    J=sic.physical_jacobian(y,0.0,mu,"methionine",h=h)
    A=Q.T@J@Q
    vals=eig(A,left=False,right=False)
    lam=vals[np.argmax(vals.real)]
    h_rows.append({"h":h,"rightmost_real_per_h":float(lam.real)})
pd.DataFrame(h_rows).to_csv(HERE/"double_h_sweep.csv",index=False)

# Exact-coordinate restrictions: eliminate one member of each conserved pool.
J=sic.physical_jacobian(y,0.0,mu,"methionine",h=1e-30)
keys=list(core.INV.keys()); rows=[]
for deps in itertools.product(*[core.INV[k] for k in keys]):
    dep=[idx[n] for n in deps]
    free=[i for i in range(N) if i not in dep]
    T=np.zeros((N,len(free))); S=np.zeros((len(free),N))
    for k,j in enumerate(free): T[j,k]=1.0; S[k,j]=1.0
    for depname,key in zip(deps,keys):
        di=idx[depname]
        for n in core.INV[key]:
            ji=idx[n]
            if ji != di: T[di,free.index(ji)] = -1.0
    A=S@J@T
    vals=eig(A,left=False,right=False)
    lam=vals[np.argmax(vals.real)]
    rows.append({"dep_cfol":deps[0],"dep_mfol":deps[1],"dep_coa":deps[2],
                 "rightmost_real_per_h":float(lam.real)})
out=pd.DataFrame(rows)
out.to_csv(HERE/"double_coordinate_basis_sweep.csv",index=False)
summary={
    "mu":mu,"SAM_uM_archived":float(r.SAM),
    "n_coordinate_choices":len(out),
    "negative_choices":int((out.rightmost_real_per_h<0).sum()),
    "positive_choices":int((out.rightmost_real_per_h>0).sum()),
    "min_rightmost_real_per_h":float(out.rightmost_real_per_h.min()),
    "max_rightmost_real_per_h":float(out.rightmost_real_per_h.max()),
    "h_sweep_min":float(pd.DataFrame(h_rows).rightmost_real_per_h.min()),
    "h_sweep_max":float(pd.DataFrame(h_rows).rightmost_real_per_h.max()),
    "interpretation":"Double precision retains a negative sign in every tested representation, but its spread is comparable to the eigenvalue magnitude; sign certification comes from the multiprecision audit."
}
(HERE/"double_sign_sweep_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
print(json.dumps(summary,indent=2))
