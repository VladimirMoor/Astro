"""Does a parabola fitted to the Kepler transit times alone predict the TESS season offsets?

    .venv/bin/python scripts/oc_extrapolate.py results/tess_followup/K00200.01

Kepler "ok" times (5-sigma outliers clipped) fitted with polynomials of degree 1 and 2;
the quadratic is extrapolated to every "ok" season of tess_seasons.csv, errors inflated by
sqrt(chi2/dof). Then Kepler + TESS together: the quadratic coefficient as dP/dt and as the
line-of-sight acceleration of the star if it were light travel time.
"""
import json, sys, numpy as np, pandas as pd
d=sys.argv[1]
s=json.load(open(f"{d}/summary.json")); P,t0=s["period"],s["t0_bkjd"]
t=pd.read_csv(f"{d}/transit_times.csv"); ok=t[t.flag=="ok"]
n,tc,e=ok.epoch.values.astype(float),ok.tc.values,ok.tc_err.values
se=pd.read_csv(f"{d}/tess_seasons.csv"); se=se[se.flag=="ok"]
def fit(n,tc,e,deg):
    X=np.vander(n,deg+1,increasing=True); W=1/e**2
    cov=np.linalg.inv(X.T@(X*W[:,None])); p=cov@(X.T@(W*tc)); r=(tc-X@p)/e
    return p,cov,(r**2).sum(),len(n)-deg-1
for _ in range(3):
    pq,_,c2,df=fit(n,tc,e,2); r=np.abs(tc-np.vander(n,3,increasing=True)@pq)/e; k=r<5*max(1,np.sqrt(c2/df))*1.0
    n,tc,e=n[k],tc[k],e[k]
print("kept", len(n), "of", len(ok))
for deg in (1,2): print(f"Kepler deg{deg}: chi2/dof {fit(n,tc,e,deg)[2]:.1f}/{fit(n,tc,e,deg)[3]}")
p,cov,chi2,dof=fit(n,tc,e,2); infl=max(1,np.sqrt(chi2/dof))
print(f"quad coef {p[2]*1440:.2e} +- {np.sqrt(cov[2,2])*1440*infl:.1e} min/epoch^2")
for _,r in se.iterrows():
    X=np.vander([r.epoch],3,increasing=True)[0]
    print(f"S{r.sectors}: TESS {r.offset*24:+.2f}+-{r.offset_err*24:.2f} h; Kepler parabola {(X@p-t0-P*r.epoch)*24:+.2f}+-{np.sqrt(X@cov@X)*infl*24:.2f} h")
N=np.r_[n,se.epoch];T=np.r_[tc,se.tc];E=np.r_[e,se.offset_err]
for deg in (1,2): print(f"Kepler+TESS deg{deg}: chi2/dof {fit(N,T,E,deg)[2]:.1f}/{fit(N,T,E,deg)[3]}")
p,cov,c2,df=fit(N,T,E,2); qe=np.sqrt(cov[2,2]*max(1,c2/df)); yr=86400e3*365.25
print(f"dP/dt {2*p[2]/P*yr:.0f} +- {2*qe/P*yr:.0f} ms/yr; as light travel time: acceleration "
      f"{2*p[2]/P**2*299792458*365.25:.0f} +- {2*qe/P**2*299792458*365.25:.0f} m/s/yr")
