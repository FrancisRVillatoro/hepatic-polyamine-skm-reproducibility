#!/usr/bin/env python3
"""Null-SAM-feedback control for the regulatory extension (m=0).

Run from inside the reproducibility repository:
    python code/m0_null_control_audit.py

The scalar m=0 folds are computed at high precision. The metabolic states at the
corresponding rho values are recomputed from the archived kinetic model and their
compatibility-restricted spectra are checked directly.
"""
from pathlib import Path
import sys, json, math
import numpy as np
import pandas as pd
import mpmath as mp
from scipy.linalg import null_space

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
DATA=ROOT/'data'
sys.path.insert(0,str(HERE))
import step3_core as core

mp.mp.dps=80
rho0=mp.mpf('0.05'); q=n=3; tau=mp.mpf('72')
Y0=(rho0/(1-rho0))**(mp.mpf(1)/q)
A=Y0

def H(y): return y**3/(1+y**3)
def rhoY(y): return y**q/(1+y**q)
def F(y,a): return A*(1+a*H(y))-y
def a_of_y(y): return (y/A-1)*(1+y**3)/y**3

# Fold condition after eliminating a: Y^4 - 2Y + 3Y0 = 0.
roots=[r for r in mp.polyroots([1,0,0,-2,3*A],maxsteps=200,error=False)
       if abs(mp.im(r))<mp.mpf('1e-60') and mp.re(r)>0]
roots=sorted([mp.re(r) for r in roots])
if len(roots)!=2: raise RuntimeError(f'expected two positive fold roots, got {roots}')
scalar=[]
for y in roots:
    a=a_of_y(y); rho=rhoY(y)
    scalar.append(dict(Y=y,a=a,rho=rho,F=F(y,a),
                       F_Y=mp.diff(lambda yy:F(yy,a),y,1),
                       F_YY=mp.diff(lambda yy:F(yy,a),y,2),
                       F_a=mp.diff(lambda aa:F(y,aa),a,1)))
scalar=sorted(scalar,key=lambda z:z['a'])
scalar[0]['fold']='high-state loss (decreasing a)'
scalar[1]['fold']='low-state loss (increasing a)'

# Representative point inside the null-control bistability window.
a_mid=mp.mpf('3.36')
ys=[mp.mpf('0.1')+mp.mpf(i)/1000 for i in range(2001)]
roots_mid=[]; lasty=ys[0]; lastv=F(lasty,a_mid)
for y in ys[1:]:
    v=F(y,a_mid)
    if lastv*v<0:
        r=mp.findroot(lambda t:F(t,a_mid),(lasty,y))
        if all(abs(r-r0)>mp.mpf('1e-30') for r0 in roots_mid): roots_mid.append(r)
    lasty,lastv=y,v
if len(roots_mid)!=3: raise RuntimeError(f'expected 3 roots at a=3.36, got {roots_mid}')

# Compatibility basis for the 46-state metabolic block.
N=len(core.M.state)
C=np.zeros((len(core.INV),N))
for i,names in enumerate(core.INV.values()):
    for name in names: C[i,core.idx[name]]=1.0
Q=null_space(C)
if Q.shape!=(N,N-len(core.INV)): raise RuntimeError(Q.shape)

# Solve every requested rho in a single monotone continuation.
def solve_targets(targets):
    targets=sorted(set(float(t) for t in targets))
    out={}; y=core.yref.copy(); cur=0.0
    for target in targets:
        nstep=max(2,int(math.ceil((target-cur)/0.02)))
        for rr in np.linspace(cur,target,nstep+1)[1:]:
            y=core.polish(y,(float(rr),float(rr),float(rr)))
        J=core.jac(y,(target,target,target))
        ev=np.linalg.eigvals(Q.T@J@Q); dom=ev[np.argmax(ev.real)]
        res=float(np.max(np.abs(core.residual(np.log(y),target,target,target))))
        out[target]=(y.copy(),dom,res); cur=target
    return out

all_rhos=[z['rho'] for z in scalar]+[rhoY(y) for y in roots_mid]
solved=solve_targets(all_rhos)
def getsol(rho): return solved[float(rho)]

rows=[]
for z in scalar:
    y,dom,res=getsol(z['rho'])
    rows.append({
      'fold':z['fold'], 'a':float(z['a']),'Y':float(z['Y']),'rho':float(z['rho']),
      'SAM_uM':float(y[core.idx['sam']]),
      'metabolic_spectral_abscissa_per_h':float(dom.real),
      'metabolic_dom_imag_per_h':float(dom.imag),
      'equilibrium_residual_inf':res,
      'F_abs':float(abs(z['F'])),'F_Y_abs':float(abs(z['F_Y'])),
      'F_YY':float(z['F_YY']),'F_a':float(z['F_a']),
      'E_met':0.0,'E_self_at_fold':1.0,'full_zero_simplicity_hprime':1.0,
    })

midrows=[]
for k,y in enumerate(roots_mid):
    rho=rhoY(y); fy=mp.diff(lambda yy:F(yy,a_mid),y,1); x,dom,res=getsol(rho)
    reg=float(fy/tau); full=max(float(dom.real),reg)
    midrows.append({
      'state':['low','middle','high'][k], 'a':float(a_mid), 'Y':float(y), 'rho':float(rho),
      'SAM_uM':float(x[core.idx['sam']]), 'F_Y':float(fy),
      'regulatory_eigenvalue_per_h':reg,
      'metabolic_spectral_abscissa_per_h':float(dom.real),
      'full_spectral_abscissa_per_h':full,
      'stability':'stable' if full<0 else 'unstable',
      'equilibrium_residual_inf':res,
    })

fold_df=pd.DataFrame(rows); mid_df=pd.DataFrame(midrows)
fold_df.to_csv(DATA/'m0_null_control_folds.csv',index=False)
mid_df.to_csv(DATA/'m0_null_control_a3p36.csv',index=False)
summary={
 'rho0':float(rho0),'q':q,'n':n,'m':0.0,'Y0_A':float(Y0),
 'a_down':float(scalar[0]['a']),'a_up':float(scalar[1]['a']),
 'bistable_width':float(scalar[1]['a']-scalar[0]['a']),
 'analytic_fold_polynomial':'Y^4 - 2 Y + 3 Y0 = 0',
 'interpretation':'explicit Y self-reinforcement alone is sufficient for bistability at m=0; SAM-to-Y metabolic feedback is not necessary but lowers both fold amplitudes and broadens the bistable interval',
 'full_system_reason':'at m=0 the constrained Jacobian is block triangular because c=0; the metabolic block is stable at both folds and hprime(0)=1 exactly',
}
(DATA/'m0_null_control_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(fold_df.to_string(index=False)); print('\nRepresentative a=3.36 states:'); print(mid_df.to_string(index=False)); print('\n'+json.dumps(summary,indent=2))
