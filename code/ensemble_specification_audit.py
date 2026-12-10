#!/usr/bin/env python3
"""Static audit of Monte-Carlo ensemble definitions used in the polyamine manuscript.

This script does not rerun the Monte Carlo campaigns. It verifies that the archived
source code at release v1.0.1/v1.0.0 core defines the sampling laws, seeds, sample
counts, free-entry counts, and stability criteria stated in the revised supplement,
and cross-checks those definitions against the canonical output CSV files.
"""
from __future__ import annotations
from pathlib import Path
import csv, hashlib, json, re
import pandas as pd

HERE = Path(__file__).resolve().parent
# Expected extracted v1.0.0 core; v1.0.1 preserves these ensemble scripts unchanged.
CANDIDATES = [
    HERE / "release" / "hepatic-polyamine-skm-reproducibility-v1.0.0",
    HERE / "hepatic-polyamine-skm-reproducibility-v1.0.0",
]
ROOT = next((p for p in CANDIDATES if p.is_dir()), None)
if ROOT is None:
    raise SystemExit("Extract hepatic-polyamine-skm-reproducibility-v1.0.0 beside this script or under release/.")

code2006 = (ROOT/"code/skm_BIOMD0000000190.py").read_text()
codedir = (ROOT/"code/directional_skm_closure.py").read_text()

# Source-level assertions: fail loudly if the archived implementation is not the one documented.
need2006 = [
    "rng = np.random.default_rng(20260801)",
    "X = rng.random((n_broad,len(free)))",
    "T[j,k] = sgn*X[i,q]",
    "rng = np.random.default_rng(20260811+z)",
    "mult = np.exp(rng.uniform(-L,L,len(free)))",
    "mag = min(abs(Theta[j,k])*mult[q],1.0)",
    "stable = alphas < 0",
]
for s in need2006:
    assert s in code2006, f"missing 2006 source pattern: {s}"
needdir = [
    "free=(np.abs(T)>1e-12) & (~np.isclose(T,1.0,rtol=0,atol=1e-10))",
    "mult=np.exp(rng.uniform(-lnf,lnf,len(ij)))",
    "Tk[ij[:,0],ij[:,1]] *= mult",
    "ev=ev[np.abs(ev)>1e-8]",
    "if abs(d.imag)<1e-7: nr+=1",
    "91000+10*f+(0 if label==\"phys\" else 1000)",
]
for s in needdir:
    assert s in codedir, f"missing directional source pattern: {s}"

# Count nonzero/fixed/free 2006 elasticities from canonical output.
e = pd.read_csv(ROOT/"data/skm_exact_elasticities.csv")
assert len(e) == 45
fixed2006 = int(e["fixed_linear"].sum())
free2006 = int((e["fixed_linear"] == 0).sum())
assert fixed2006 == 11 and free2006 == 34

r2006 = pd.read_csv(ROOT/"data/skm_robustness.csv")
rd = pd.read_csv(ROOT/"data/directional_skm_robustness.csv")

spec=[]
spec.append(dict(model="2006",endpoint="calibrated",ensemble="sign_only",factor="",
                 n=200000,seed=20260801,free_elasticities=34,fixed_nonzero_elasticities=11,
                 perturbation="theta = sign(theta*) U; U iid Uniform(0,1)",
                 truncation="none beyond U in [0,1]",mode_filter="none",
                 stable_criterion="max Re eig(Lambda Theta) < 0",unstable_type_threshold="|Im lambda_dom| < 1e-8: real; otherwise complex"))
for z,f in enumerate([1.5,2,3,5,10]):
    spec.append(dict(model="2006",endpoint="calibrated",ensemble="anchored",factor=f,
                     n=100000,seed=20260811+z,free_elasticities=34,fixed_nonzero_elasticities=11,
                     perturbation="theta = sign(theta*) min(|theta*| exp(V),1); V iid Uniform(-ln f,ln f)",
                     truncation="absolute magnitude capped at 1",mode_filter="none",
                     stable_criterion="max Re eig(Lambda Theta) < 0",unstable_type_threshold="|Im lambda_dom| < 1e-8: real; otherwise complex"))
for endpoint,offset,free in [("physiological",0,126),("proliferative",1000,124)]:
    for f,n in [(2,5000),(3,20000),(5,20000)]:
        spec.append(dict(model="2012 directional",endpoint=endpoint,ensemble="anchored_directional",factor=f,
                         n=n,seed=91000+10*f+offset,free_elasticities=free,fixed_nonzero_elasticities="all nonzero theta excluded by free mask",
                         perturbation="theta = theta* exp(V); V iid Uniform(-ln f,ln f)",
                         truncation="none",mode_filter="discard |lambda| <= 1e-8",
                         stable_criterion="max Re remaining eig(Lambda Theta) < 0",unstable_type_threshold="|Im lambda_dom| < 1e-7: real; otherwise complex"))

out=pd.DataFrame(spec)
out.to_csv(HERE/"ensemble_sampling_specification.csv",index=False)

# Cross-check canonical output row counts/sample counts/free counts.
assert int(r2006.loc[r2006.ensemble=="sign_only","n"].iloc[0]) == 200000
for f in [1.5,2,3,5,10]:
    row=r2006[(r2006.ensemble=="anchored") & (r2006.factor==f)].iloc[0]
    assert int(row.n)==100000
for endpoint,label in [("physiological","phys"),("proliferative","prol")]:
    free=126 if label=="phys" else 124
    for f,n in [(2,5000),(3,20000),(5,20000)]:
        row=rd[(rd.endpoint==label)&(rd.factor==f)].iloc[0]
        assert int(row.n)==n and int(row.n_free_elasticities)==free

summary={
    "release_root":str(ROOT),
    "source_sha256":{
        "skm_BIOMD0000000190.py":hashlib.sha256((ROOT/"code/skm_BIOMD0000000190.py").read_bytes()).hexdigest(),
        "directional_skm_closure.py":hashlib.sha256((ROOT/"code/directional_skm_closure.py").read_bytes()).hexdigest(),
        "skm_robustness.csv":hashlib.sha256((ROOT/"data/skm_robustness.csv").read_bytes()).hexdigest(),
        "directional_skm_robustness.csv":hashlib.sha256((ROOT/"data/directional_skm_robustness.csv").read_bytes()).hexdigest(),
    },
    "polyamine_2006":{"nonzero_elasticities":45,"fixed":11,"free":34},
    "directional_2012":{"free_physiological":126,"free_proliferative":124},
    "source_pattern_checks":"PASS",
    "canonical_output_checks":"PASS",
    "note":"No Monte Carlo campaign was rerun; this is a static specification/output consistency audit of the archived deterministic implementation."
}
(HERE/"ensemble_specification_audit.json").write_text(json.dumps(summary,indent=2)+"\n")
print(json.dumps(summary,indent=2))
print("WROTE", HERE/"ensemble_sampling_specification.csv")
