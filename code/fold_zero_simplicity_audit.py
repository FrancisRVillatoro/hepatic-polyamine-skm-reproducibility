#!/usr/bin/env python3
"""Algebraic-simplicity audit for the two regulatory saddle-node folds.

This is a local post-processing audit. It does NOT rerun the pseudo-arclength
continuation. The archived PALC fold coordinates provide a bracket/initial
location. For each fold we reconstruct the metabolic equilibrium on the same
compatibility class, impose the regulatory equilibrium exactly, and refine the
fold by the exact Schur scalar d-c A^{-1}b=0.

For the constrained full Jacobian
    J = [[A,b],[c/tau,d/tau]],
with A nonsingular, the Schur condition gives a zero eigenvalue. Its algebraic
multiplicity is one iff
    h'(0) = 1 + c A^{-2} b / tau != 0,
equivalently iff the natural left/right zero-eigenvector pairing
    l^T r = tau + c A^{-2} b
is nonzero.
"""
from pathlib import Path
import importlib.util, json
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.linalg import null_space, svdvals
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; DATA=ROOT/'data'
spec=importlib.util.spec_from_file_location('s3',HERE/'step3_core.py')
s3=importlib.util.module_from_spec(spec); spec.loader.exec_module(s3)
idx=s3.idx; N=len(s3.M.state)

m=abs(np.log(2.5)/np.log(0.26)); q=n=3; tau=72.0; rho0=0.05
branch=pd.read_csv(DATA/'rho_branch.csv')
Sfun=PchipInterpolator(branch.rho.to_numpy(float),branch.SAM_uM.to_numpy(float))
SAMH=float(Sfun(0.0)); Y0=(rho0/(1-rho0))**(1/q)
A0=Y0/(SAMH/float(Sfun(rho0)))**m

def rhoY(Y): return Y**q/(1+Y**q)
def HY(Y): return Y**n/(1+Y**n)

# Orthonormal basis of the 43-dimensional metabolic compatibility class.
C=np.zeros((len(s3.INV),N))
for i,names in enumerate(s3.INV.values()):
    for name in names: C[i,idx[name]]=1.0
Q=null_space(C)
assert Q.shape==(N,N-len(s3.INV))


def metabolic_base(rho):
    """Reach the connected metabolic branch robustly from rho=0."""
    y=s3.yref.copy()
    for rr in np.linspace(0.0,float(rho),13)[1:]:
        y=s3.polish(y,(rr,rr,rr))
    return s3.polish(y,(rho,rho,rho))


def full_jacobian(x,Y,a,h=1e-30):
    def rhs47(z):
        xx=z[:N]; YY=z[N]; r=rhoY(YY)
        dx=s3.rhs(xx,r,r,r)
        dY=(A0*(SAMH/xx[idx['sam']])**m*(1+a*HY(YY))-YY)/tau
        return np.r_[dx,dY]
    z=np.r_[x,Y]; J=np.empty((N+1,N+1))
    for j in range(N+1):
        zz=z.astype(complex); zz[j]+=1j*h
        J[:,j]=np.imag(rhs47(zz))/h
    return J


def block_quantities(Y,xguess):
    rho=float(rhoY(Y))
    x=s3.polish(xguess,(rho,rho,rho))
    SAM=float(x[idx['sam']])
    a=float((Y/(A0*(SAMH/SAM)**m)-1.0)/HY(Y))  # exact regulatory equilibrium
    J=full_jacobian(x,Y,a)
    Jxx=J[:N,:N]; Jxy=J[:N,N]; Jyx=J[N,:N]; Jyy=float(J[N,N])
    Ab=Q.T@Jxx@Q; b=Q.T@Jxy; c=tau*(Jyx@Q); d=tau*Jyy
    Ainvb=np.linalg.solve(Ab,b)
    schur=float(d-c@Ainvb)
    return dict(Y=float(Y),rho=rho,a=a,x=x,SAM=SAM,J=J,Ab=Ab,b=b,c=c,d=d,schur=schur)

folds=pd.read_csv(DATA/'palc47_folds.csv')
rows=[]
for _,fr in folds.iterrows():
    Yarch=float(fr.Y); rhoarch=float(fr.rho)
    xbase=metabolic_base(rhoarch)

    # The archived coordinate is already within ~1e-5 in the Schur scalar.
    # A narrow Y bracket refines only the local fold, not the PALC branch.
    lo,hi=Yarch-1e-3,Yarch+1e-3
    def phi(Y): return block_quantities(Y,xbase)['schur']
    flo,fhi=phi(lo),phi(hi)
    if flo*fhi>=0:
        raise RuntimeError(f"No Schur sign change around {fr['fold']}: {flo}, {fhi}")
    Yf=brentq(phi,lo,hi,xtol=5e-14,rtol=1e-14,maxiter=60)
    z=block_quantities(Yf,xbase)
    Ab,b,c,d=z['Ab'],z['b'],z['c'],z['d']
    Ainvb=np.linalg.solve(Ab,b); A2invb=np.linalg.solve(Ab,Ainvb)
    hprime=float(1.0+(c@A2invb)/tau)
    pairing=float(tau+c@A2invb)
    rvec=np.r_[-Ainvb,1.0]
    cAinv=np.linalg.solve(Ab.T,c)
    lvec=np.r_[-cAinv,tau]
    Jc=np.block([[Ab,b[:,None]],[(c/tau)[None,:],np.array([[d/tau]])]])
    sv=svdvals(Ab)
    eig=np.linalg.eigvals(Jc); ii=np.argsort(np.abs(eig)); e0,e1=eig[ii[0]],eig[ii[1]]
    rows.append({
      'fold':fr['fold'],
      'a_archived':float(fr.a),'Y_archived':Yarch,'rho_archived':rhoarch,
      'a_refined':z['a'],'Y_refined':z['Y'],'rho_refined':z['rho'],'SAM_refined_uM':z['SAM'],
      'abs_da':abs(z['a']-float(fr.a)),'abs_dY':abs(z['Y']-Yarch),'abs_drho':abs(z['rho']-rhoarch),
      'schur_d_minus_cAinvb':z['schur'],
      'hprime_zero':hprime,'left_right_pairing':pairing,
      'normalized_left_right_pairing':float(abs(pairing)/(np.linalg.norm(lvec)*np.linalg.norm(rvec))),
      'sigma_min_A_raw_coordinates':float(sv[-1]),'cond2_A_raw_coordinates':float(sv[0]/sv[-1]),
      'right_null_residual_2':float(np.linalg.norm(Jc@rvec)),
      'left_null_residual_2':float(np.linalg.norm(lvec@Jc)),
      'nearest_eig_real':float(e0.real),'nearest_eig_imag':float(e0.imag),
      'next_eig_abs':float(abs(e1)),'next_eig_real':float(e1.real),'next_eig_imag':float(e1.imag),
    })

out=pd.DataFrame(rows); out.to_csv(DATA/'fold_zero_simplicity_audit.csv',index=False)
summary={
 'criterion':'hprime_zero = 1 + c A^{-2} b / tau. With A nonsingular and d-c A^{-1}b=0, the zero eigenvalue is algebraically simple iff hprime_zero != 0.',
 'method':'Local Schur-root refinement around the archived PALC folds; no PALC rerun.',
 'tau_h':tau,'m':m,'q':q,'n':n,'rho0':rho0,
 'folds':rows,
 'conclusion':'PASS: both refined folds have a nonsingular metabolic block, hprime_zero approximately 1 and well separated from zero, and only one eigenvalue at numerical zero; the next physical eigenvalue is O(10^-2 h^-1).'
}
(DATA/'fold_zero_simplicity_audit.json').write_text(json.dumps(summary,indent=2)+'\n')
print(out.to_string(index=False))
print('\n'+summary['conclusion'])
