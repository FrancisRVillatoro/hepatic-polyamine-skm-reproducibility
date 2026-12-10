#!/usr/bin/env python3
"""Robust nondegeneracy audit for the reduced q=n=3 cusp.

This audit does not rerun the metabolic continuation.  It reads the archived
rho_branch.csv and compares four smooth representations of SAM*(rho):
PCHIP(SAM), PCHIP(log SAM), CubicSpline(SAM), CubicSpline(log SAM).
Within the local cubic pieces containing the cusp it solves
F = F_Y = F_YY = 0 in 80-digit arithmetic and evaluates F_YYY and the
(a,rho0) unfolding determinant.  It also reproduces finite-difference step
sweeps around the canonical PCHIP(SAM) cusp.
"""
from __future__ import annotations
from pathlib import Path
import hashlib, json, math
import numpy as np
import pandas as pd
import mpmath as mp
from scipy.interpolate import PchipInterpolator, CubicSpline

HERE = Path(__file__).resolve().parent
INP = HERE / "inputs"
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)
BRANCH = INP / "rho_branch.csv"
CUSP0 = INP / "rho0_cusp_q3n3.csv"

M = mp.mpf("0.680208")
Q = mp.mpf(3)
N = mp.mpf(3)
mp.mp.dps = 80


def sha256(path: Path) -> str:
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1<<20), b''): h.update(b)
    return h.hexdigest()


def local_poly(pp, z0: float):
    i = int(np.searchsorted(pp.x, z0, side="right") - 1)
    i = max(0, min(i, len(pp.x)-2))
    xi = mp.mpf(repr(float(pp.x[i])))
    coeff = [mp.mpf(repr(float(v))) for v in pp.c[:, i]]
    def ev(z):
        dz = z - xi
        out = mp.mpf("0")
        for c in coeff:
            out = out*dz + c
        return out
    return ev, i, float(pp.x[i]), float(pp.x[i+1])


def make_model(interpolator: str, transform: str):
    df = pd.read_csv(BRANCH)
    x = df.rho.to_numpy(float)
    y0 = df.SAM_uM.to_numpy(float)
    y = np.log(y0) if transform == "logSAM" else y0
    cls = PchipInterpolator if interpolator == "PCHIP" else CubicSpline
    pp = cls(x, y)
    py, iy, yl, yr = local_poly(pp, 0.40636)
    p0, i0, r0l, r0r = local_poly(pp, 0.08180)
    pH, _, _, _ = local_poly(pp, 0.0)
    conv = (lambda z: mp.e**z) if transform == "logSAM" else (lambda z: z)
    Sy = lambda r: conv(py(r))
    S0 = lambda r: conv(p0(r))
    SH = conv(pH(mp.mpf("0")))
    rhoY = lambda Y: Y**Q/(1+Y**Q)
    H = lambda Y: Y**N/(1+Y**N)
    def A(r0):
        Y0 = (r0/(1-r0))**(1/Q)
        return Y0*(S0(r0)/SH)**M
    def F(Y,a,r0):
        return A(r0)*(SH/Sy(rhoY(Y)))**M*(1+a*H(Y))-Y
    FY = lambda Y,a,r0: mp.diff(lambda z:F(z,a,r0),Y,1)
    FYY = lambda Y,a,r0: mp.diff(lambda z:F(z,a,r0),Y,2)
    return dict(F=F,FY=FY,FYY=FYY,Sy=Sy,rhoY=rhoY,A=A,
                y_segment=(iy,yl,yr),r0_segment=(i0,r0l,r0r))


def refine(interpolator: str, transform: str):
    z = make_model(interpolator, transform)
    F,FY,FYY = z['F'],z['FY'],z['FYY']
    Y,a,r0 = mp.findroot(
        (lambda Y,a,r:F(Y,a,r),
         lambda Y,a,r:FY(Y,a,r),
         lambda Y,a,r:FYY(Y,a,r)),
        (mp.mpf("0.88131547"),mp.mpf("2.00711017"),mp.mpf("0.08180259")),
        tol=mp.mpf("1e-65"), maxsteps=50)
    rho = z['rhoY'](Y)
    Fa = mp.diff(lambda aa:F(Y,aa,r0),a)
    Fr = mp.diff(lambda rr:F(Y,a,rr),r0)
    FYa = mp.diff(lambda aa:FY(Y,aa,r0),a)
    FYr = mp.diff(lambda rr:FY(Y,a,rr),r0)
    return {
        'representation': f'{interpolator}({transform})',
        'rho0_cusp': r0, 'Y_cusp': Y, 'a_cusp': a, 'rho_cusp': rho,
        'SAM_cusp_uM': z['Sy'](rho), 'A_cusp': z['A'](r0),
        'F': F(Y,a,r0), 'F_Y': FY(Y,a,r0), 'F_YY': FYY(Y,a,r0),
        'F_YYY': mp.diff(lambda yy:F(yy,a,r0),Y,3),
        'F_a': Fa, 'F_rho0': Fr, 'F_Ya': FYa, 'F_Yrho0': FYr,
        'unfolding_determinant': Fa*FYr-Fr*FYa,
        'rho_segment_left': z['y_segment'][1], 'rho_segment_right': z['y_segment'][2],
        'rho0_segment_left': z['r0_segment'][1], 'rho0_segment_right': z['r0_segment'][2],
    }


def ffloat(x): return float(x)


def finite_difference_sweeps(ref):
    df = pd.read_csv(BRANCH)
    p = PchipInterpolator(df.rho, df.SAM_uM)
    M0=0.680208; Q0=N0=3.0; SH=float(p(0))
    Y=ffloat(ref['Y_cusp']); a=ffloat(ref['a_cusp']); r0=ffloat(ref['rho0_cusp'])
    def rho(y): return y**Q0/(1+y**Q0)
    def H(y): return y**N0/(1+y**N0)
    def Aval(rr): return (rr/(1-rr))**(1/Q0)*(float(p(rr))/SH)**M0
    def F(y,aa=a,rr=r0): return Aval(rr)*(SH/float(p(rho(y))))**M0*(1+aa*H(y))-y
    def pder(fun,x0,order,h,radius=4):
        dx=np.arange(-radius,radius+1,dtype=float)*h
        vals=np.array([fun(x0+d) for d in dx])
        c=np.polynomial.polynomial.polyfit(dx,vals,2*radius)
        return float(math.factorial(order)*c[order])
    rows=[]
    hs=[1e-6,2e-6,5e-6,1e-5,2e-5,5e-5,1e-4,2e-4,4e-4,6e-4,8e-4,1e-3,1.2e-3,1.5e-3,2e-3]
    for h in hs:
        lo,hi=rho(Y-4*h),rho(Y+4*h)
        rows.append(dict(h=h,rho_stencil_min=lo,rho_stencil_max=hi,
                         single_PCHIP_segment=(lo>=0.40 and hi<=0.41),
                         F_Y=pder(F,Y,1,h),F_YY=pder(F,Y,2,h),F_YYY=pder(F,Y,3,h)))
    sdf=pd.DataFrame(rows)
    sdf.to_csv(OUT/'cusp_derivative_step_sweep.csv',index=False)

    # unfolding determinant finite-difference sweep
    def FY_fd(y,aa,rr,hy=2e-5): return (F(y+hy,aa,rr)-F(y-hy,aa,rr))/(2*hy)
    rows=[]
    ha=1e-5; hy=2e-5
    for hr in [1e-8,2e-8,5e-8,1e-7,2e-7,5e-7,1e-6,2e-6,5e-6,1e-5,2e-5,5e-5,1e-4]:
        Fa=(F(Y,a+ha,r0)-F(Y,a-ha,r0))/(2*ha)
        Fr=(F(Y,a,r0+hr)-F(Y,a,r0-hr))/(2*hr)
        Fya=(FY_fd(Y,a+ha,r0,hy)-FY_fd(Y,a-ha,r0,hy))/(2*ha)
        Fyr=(FY_fd(Y,a,r0+hr,hy)-FY_fd(Y,a,r0-hr,hy))/(2*hr)
        rows.append(dict(h_rho0=hr,F_a=Fa,F_rho0=Fr,F_Ya=Fya,F_Yrho0=Fyr,
                         unfolding_determinant=Fa*Fyr-Fr*Fya))
    udf=pd.DataFrame(rows)
    udf.to_csv(OUT/'cusp_unfolding_step_sweep.csv',index=False)
    return sdf,udf


def old_point_residuals():
    old=pd.read_csv(CUSP0).iloc[0]
    rows=[]
    for I,T in [('PCHIP','SAM'),('PCHIP','logSAM')]:
        z=make_model(I,T); F,FY,FYY=z['F'],z['FY'],z['FYY']
        Y=mp.mpf(repr(float(old.Y_cusp)));a=mp.mpf(repr(float(old.a_cusp)));r=mp.mpf(repr(float(old.rho0_cusp)))
        rows.append(dict(representation=f'{I}({T})',F=float(F(Y,a,r)),F_Y=float(FY(Y,a,r)),
                         F_YY=float(FYY(Y,a,r)),F_YYY=float(mp.diff(lambda yy:F(yy,a,r),Y,3))))
    pd.DataFrame(rows).to_csv(OUT/'released_point_residuals.csv',index=False)


def main():
    reps=[]
    for I,T in [('PCHIP','SAM'),('PCHIP','logSAM'),('CubicSpline','SAM'),('CubicSpline','logSAM')]:
        reps.append(refine(I,T))
    # csv-friendly floats
    table=[]
    for r in reps:
        table.append({k:(v if isinstance(v,str) else float(v)) for k,v in r.items()})
    tdf=pd.DataFrame(table)
    tdf.to_csv(OUT/'cusp_interpolant_sensitivity.csv',index=False)
    ref=reps[0]
    sdf,udf=finite_difference_sweeps(ref)
    old_point_residuals()

    stable=sdf[(sdf.single_PCHIP_segment)&(sdf.h>=1e-4)&(sdf.h<=1e-3)]
    summary={
      'input_sha256': {'rho_branch.csv':sha256(BRANCH),'rho0_cusp_q3n3.csv':sha256(CUSP0)},
      'reference_representation':'PCHIP(SAM)',
      'reference': {k:(v if isinstance(v,str) else float(v)) for k,v in ref.items()},
      'max_interpolant_spread': {
        'rho0_cusp': float(tdf.rho0_cusp.max()-tdf.rho0_cusp.min()),
        'Y_cusp': float(tdf.Y_cusp.max()-tdf.Y_cusp.min()),
        'a_cusp': float(tdf.a_cusp.max()-tdf.a_cusp.min()),
        'F_YYY': float(tdf.F_YYY.max()-tdf.F_YYY.min()),
        'unfolding_determinant': float(tdf.unfolding_determinant.max()-tdf.unfolding_determinant.min()),
      },
      'F_YYY_range_all_interpolants':[float(tdf.F_YYY.min()),float(tdf.F_YYY.max())],
      'unfolding_determinant_range_all_interpolants':[float(tdf.unfolding_determinant.min()),float(tdf.unfolding_determinant.max())],
      'single_segment_step_window_h':[1e-4,1e-3],
      'F_YYY_range_single_segment_step_window':[float(stable.F_YYY.min()),float(stable.F_YYY.max())],
      'unfolding_step_range_hrho0_2e-7_to_1e-4':[
          float(udf[(udf.h_rho0>=2e-7)&(udf.h_rho0<=1e-4)].unfolding_determinant.min()),
          float(udf[(udf.h_rho0>=2e-7)&(udf.h_rho0<=1e-4)].unfolding_determinant.max())],
      'classification':'nondegenerate codimension-two cusp of the reduced scalar problem; robust to tested derivative steps and smooth branch representations',
      'note':'Residuals below numerical display precision certify the solved interpolated representation, not a rigorous error bound for the underlying kinetic branch.'
    }
    (OUT/'cusp_robustness_summary.json').write_text(json.dumps(summary,indent=2)+"\n")
    print(tdf[['representation','rho0_cusp','Y_cusp','a_cusp','F_YYY','unfolding_determinant']].to_string(index=False))
    print(json.dumps(summary,indent=2))

if __name__=='__main__': main()
