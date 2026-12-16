"""Paper 3 pilot and width scans. All outputs are written only under paper3/out."""
from shapes import *
import json, csv, time, argparse
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import expm
from scipy.signal import find_peaks
from reduced import Local
from scipy.interpolate import BarycentricInterpolator
import scipy.sparse as sp
import scipy.sparse.linalg as sla
OUT=HERE/"out"
OUT.mkdir(exist_ok=True)
OMEGA=4.956508

def geometry(pb,name,sl,edges,H=H0):
    func=profile(name); s=sl/pb.kt_ref
    err=0.
    for a,b in zip(edges[:-1],edges[1:]):
        x=a+(pb.mesh.xg+1)*(b-a)/2
        xx=np.linspace(a,b,101)
        val=BarycentricInterpolator(x,func(x,H,s))(xx)
        err=max(err,float(np.max(abs(val-func(xx,H,s)))))
    return err

def radiation(pb,name,sl,edges,inc):
    """Full column solve with recovered interior fields; independent flux accounting."""
    nb=pb.nb; m=pb.fp[inc]; j=pb.fi.index(m); md=pb.md
    depth=lambda x:profile(name)(x,H0,sl/pb.kt_ref)
    # Assemble block tridiagonal condensed matrix, without mirror assumption.
    diag=[np.zeros((nb,nb),complex) for _ in edges]
    upper=[]; lower=[]; recovered=[]
    for a,b in zip(edges[:-1],edges[1:]):
        A=pb.column_matrix(a,b,depth)
        B=np.r_[pb.L,pb.R]
        X=sla.splu(A[pb.I][:,pb.I].tocsc()).solve(A[pb.I][:,B].toarray())
        Z=A[B][:,B].toarray()-A[B][:,pb.I]@X
        i=len(upper); diag[i]+=Z[:nb,:nb]; diag[i+1]+=Z[nb:,nb:]
        upper.append(Z[:nb,nb:]); lower.append(Z[nb:,:nb]); recovered.append(X)
    diag[0]+=pb.DL; diag[-1]-=pb.DR
    rhs=np.zeros((len(edges),nb),complex)
    rhs[0]=-(pb.Ff-pb.DL@pb.Wf)[:,j]
    # Block Thomas elimination.
    for i in range(len(upper)):
        X=np.linalg.solve(diag[i],np.column_stack([upper[i],rhs[i]]))
        upper[i]=X[:,:nb]; rhs[i]=X[:,-1]
        diag[i+1]-=lower[i]@upper[i]; rhs[i+1]-=lower[i]@rhs[i]
    w=np.zeros_like(rhs); w[-1]=np.linalg.solve(diag[-1],rhs[-1])
    for i in range(len(upper)-1,-1,-1):
        w[i]=rhs[i]-upper[i]@w[i+1]
    # Isolate PML elements with the same assembly; restore shared state immediately.
    oldmat=pb.mesh.mat.copy()
    pabs=0.
    try:
        core.QM.append((0*core.QM[0][0],0*core.QM[0][1]))
        pb.mesh.mat=np.where(pb.mesh.pml,oldmat,2)
        for i,(a,b) in enumerate(zip(edges[:-1],edges[1:])):
            v=np.zeros(pb.N,complex); B=np.r_[pb.L,pb.R]
            v[B]=np.r_[w[i],w[i+1]]; v[pb.I]=-recovered[i]@v[B]
            Ap=pb.column_matrix(a,b,depth)
            pabs+=-0.5*pb.Om*np.imag(np.vdot(v,Ap@v))
    finally:
        pb.mesh.mat=oldmat; core.QM.pop()
    af=pb.Wfi@w[-1]; ab=pb.Wbi@(w[0]-pb.Wf[:,j])
    FL=pb.Ff[:,j]+pb.Fb@ab; FR=pb.Ff@af
    flux=lambda v,f:0.5*pb.Om*np.imag(np.vdot(v,f))
    left,right=flux(w[0],FL),flux(w[-1],FR)
    pi=md.P[m]
    gt=sum(abs(af[pb.fi.index(k)])**2*md.P[k] for k in pb.fp)
    gr=sum(abs(ab[pb.bi.index(k)])**2*abs(md.P[k]) for k in pb.bp)
    nong=right-gt+pi-left-gr
    return dict(pml=float(pabs/pi),nonguided=float(nong/pi),
                flux_closure=float((left-right-pabs)/pi),
                direct=float((pabs+nong)/pi),raw_deficit=float(1-(gt+gr)/pi))

def evaluate(pb,name,sl,levels=0,check_flux=False):
    start=time.perf_counter(); o=solve(pb,name,sl,levels)
    i,j=positions(pb); edges=o["edges"]
    row=dict(shape=name,width=float(sl),p=pb.cfg["p"],epu=pb.cfg["epu"],
             grade=levels,nL=pb.cfg["nL"],nS=pb.cfg["nS"],nP=pb.cfg["nP"],
             Ls=pb.cfg["Ls"],Lp=pb.cfg["Lp"],beta=pb.cfg["beta"],
             margin=pb.cfg["margin"],partner=float(o["T"][i,j]),
             same=float(o["T"][i,i]),transmitted=float(o["T"][i].sum()),
             reflected=float(o["R"][i].sum()),deficit=float(o["rad"][i]),
             reciprocity=float(o["recip"]),columns=len(edges)-1,
             min_dx=float(np.min(np.diff(edges))),geometry_error=geometry(pb,name,sl,edges))
    if check_flux: row.update(radiation(pb,name,sl,edges,i))
    row["seconds"]=time.perf_counter()-start
    print(json.dumps(row),flush=True)
    return row

def save(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (OUT/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)

def pilot():
    rows=[]
    pb=problem(omega=OMEGA)
    for name in SHAPES:
        for sl in (4.,9.915,24.):
            rows.append(evaluate(pb,name,sl,4 if name=="elliptic" else 0,check_flux=sl!=24.))
            save("pilot.csv",rows)
        for changes in (dict(p=6),dict(epu=3.),dict(Ls=4.,nS=6),dict(margin=2.)):
            rows.append(evaluate(problem(dict(core.SCAN,**changes),omega=OMEGA),name,9.915,4 if name=="elliptic" else 0))
            save("pilot.csv",rows)
        if name=="elliptic":
            for lev in (0,2,6,8):
                rows.append(evaluate(pb,name,9.915,lev))
                save("pilot.csv",rows)

def phase_model(pb):
    """Direct local modes and scaled flat-guide modes with descending physical branch numbering."""
    loc=Local(pb,H0,nd=41)
    i,j=positions(pb)
    if loc.minmac<0.8: raise RuntimeError("Local mode tracking not reliable")
    ds=loc.d
    scaled=[]
    for d in ds:
        md=core.F.Modes(core.F.safe_matrices(pb.mesh,core.QM),pb.Om*(1+d))
        fp=core.RS.trapped(md)
        if len(fp)<3: raise RuntimeError("Scaled pair not trapped")
        scaled.append((md.k[fp[-2]].real-md.k[fp[-3]].real)/(1+d))
    gap=CubicSpline(ds,scaled)
    localgap=loc.K[:,i]-loc.K[:,j]
    save("local_modes.csv",[dict(depth=d,gap_scaled=g,gap_local=l,
          C_real=c.real,C_imag=c.imag) for d,g,l,c in zip(ds,scaled,localgap,loc.C[:,j,i])])
    return loc,gap,i,j

def reduced(loc,gap,i,j,name,sl):
    # Parameter theta makes ellipse regular: t=-cos(theta); d=H sin(theta).
    # For other shapes, split uniform t at apex, use midpoint integration.
    s=sl/loc.pb.kt_ref; N=max(2000,int(40*s))
    N+=N%2; u=np.linspace(0,np.pi,N+1)
    t=-np.cos(u) if name=="elliptic" else np.linspace(-1,1,N+1)
    d=profile(name)(t,H0,2.)
    tm=(t[:-1]+t[1:])/2
    dm=(d[:-1]+d[1:])/2 if name=="elliptic" else profile(name)(tm,H0,2.)
    dx=np.diff(t)*s/2; dd=np.diff(d)
    k=loc.kf(dm); C=loc.Cf(dm)
    phi=np.cumsum(dx*(k[:,i]-k[:,j]))-0.5*dx*(k[:,i]-k[:,j])
    first=np.sum(dd*C[:,j,i]*np.exp(1j*phi))
    Phi=float(np.sum(dx*(k[:,i]-k[:,j])))
    phase=float(np.sum(dx*gap(dm)))
    A0=loc.C[0,j,i]/(1j*(loc.K[0,i]-loc.K[0,j]))
    AH=loc.C[-1,j,i]/(1j*(loc.K[-1,i]-loc.K[-1,j]))
    edge=-(4 if name=="parabolic" else 2)*H0/s*A0*(1+np.exp(1j*Phi))
    apex=4*H0/s*AH*np.exp(1j*Phi/2) if name=="triangular" else 0j
    if name=="elliptic": edge=complex(np.nan,np.nan)
    mat=C*dd[:,None,None]
    for n in range(k.shape[1]):mat[:,n,n]+=1j*dx*k[:,n]
    Y=np.eye(k.shape[1],dtype=complex)
    for U in expm(mat):Y=U@Y
    return dict(phase=phase,phase_local=Phi,first=float(abs(first)**2),
                edge=float(abs(edge)**2),edge_apex=float(abs(edge+apex)**2),
                interior_abs=float(abs(first-edge-apex)),reduced=float(abs(Y[j,i])**2),
                first_real=first.real,first_imag=first.imag,edge_real=edge.real,edge_imag=edge.imag,
                apex_real=apex.real,apex_imag=apex.imag)

def sweep(lo,hi,step):
    pb=problem(omega=OMEGA);loc,gap,i,j=phase_model(pb)
    rows=[]
    for name in SHAPES:
        for sl in np.arange(lo,hi+step/2,step):
            row=evaluate(pb,name,sl,6 if name=="elliptic" else 0)
            row.update(reduced(loc,gap,i,j,name,sl))
            rows.append(row);save("sweep.csv",rows)
    matches=[]
    phase_rate={n:reduced(loc,gap,i,j,n,1.)["phase"] for n in SHAPES}
    for ref in (4.,9.915,24.,40.):
        for match in ("area","phase"):
            for name in SHAPES:
                sl=ref*(AREAS["parabolic"]/AREAS[name] if match=="area" else phase_rate["parabolic"]/phase_rate[name])
                row=evaluate(pb,name,sl,6 if name=="elliptic" else 0)
                row.update(match=match,reference_width=ref,area=H0*sl/pb.kt_ref*AREAS[name])
                row.update(reduced(loc,gap,i,j,name,sl))
                matches.append(row);save("matched.csv",matches)
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(11,4))
    extrema=[]
    for n in SHAPES:
        a=[r for r in rows if r["shape"]==n];y=np.array([r["partner"] for r in a])
        ax[0].plot([r["width"] for r in a],y,label=n);ax[1].plot([abs(r["phase"]) for r in a],y,label=n)
        for kind,ix in (("max",find_peaks(y)[0]),("min",find_peaks(-y)[0])):
            for k in ix:extrema.append(dict(kind=kind,**a[k]))
    ax[0].set(xlabel="Width / reference wavelength",ylabel="Partner power")
    ax[1].set(xlabel="Accumulated phase (rad)",ylabel="Partner power")
    ax[0].legend();fig.tight_layout();fig.savefig(OUT/"width_phase.png",dpi=250)
    save("extrema.csv",extrema)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",choices=["pilot","sweep"])
    p.add_argument("--lo",type=float,default=2.);p.add_argument("--hi",type=float,default=60.)
    p.add_argument("--step",type=float,default=1.)
    a=p.parse_args()
    if a.stage=="pilot":pilot()
    else:sweep(a.lo,a.hi,a.step)
