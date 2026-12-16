"""Check the integration-by-parts identity independently of subtracting terms."""
from pathlib import Path
import csv,json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson,simpson
HERE=Path(__file__).resolve().parent
rows=list(csv.DictReader((HERE/"out"/"local_modes.csv").open()))
d=np.array([float(r["depth"]) for r in rows])
K=CubicSpline(d,[float(r["gap_local"]) for r in rows])
C=CubicSpline(d,[complex(float(r["C_real"]),float(r["C_imag"])) for r in rows])
H=d[-1];kt=.9275
def A(z):return C(z)/(1j*K(z))
def Ap(z):return (C(z,1)*K(z)-C(z)*K(z,1))/(1j*K(z)**2)
results=[]
for name in ("parabolic","triangular"):
    for width in (9.915,36.,100.):
        s=width/kt
        phase=0.;I=0j;interior=0j
        for sign,lo,hi in ((-1,-1,0),(1,0,1)):
            t=np.linspace(lo,hi,4001)
            if name=="parabolic":z=H*(1-t*t);zt=-2*H*t;ztt=-2*H
            else:z=H*(1-sign*t);zt=np.full_like(t,-sign*H);ztt=0.
            phi=phase+cumulative_simpson(s/2*K(z),x=t,initial=0)
            e=np.exp(1j*phi)
            I+=simpson(zt*C(z)*e,x=t)
            interior-=simpson(2/s*(ztt*A(z)+zt*zt*Ap(z))*e,x=t)
            phase=phi[-1]
        E=-(4 if name=="parabolic" else 2)*H/s*A(0)*(1+np.exp(1j*phase))
        apex=4*H/s*A(H)*np.exp(1j*phase/2) if name=="triangular" else 0j
        results.append(dict(shape=name,width=width,phase=float(phase),
                            first_abs=float(abs(I)),boundary_abs=float(abs(E+apex)),
                            interior_abs=float(abs(interior)),identity_residual=float(abs(I-E-apex-interior))))
with (HERE/"out"/"jump_identity.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
print(json.dumps(results,indent=2))
