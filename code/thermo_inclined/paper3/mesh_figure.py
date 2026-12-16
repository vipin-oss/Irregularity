"""Render the actual element-column geometry used by the pilot."""
from shapes import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import BarycentricInterpolator
plt.rcParams["svg.fonttype"]="none"
pb=problem(omega=4.956508);sl=9.915;s=sl/pb.kt_ref
fig,axes=plt.subplots(3,2,figsize=(11,8))
for i,name in enumerate(SHAPES):
    e=core.half_edges(s,pb.cfg,grade=(4,.5) if name=="elliptic" else None)
    edges=np.r_[e,-e[-2::-1]]
    f=profile(name)
    for j,ax in enumerate(axes[i]):
        for a,b in zip(edges[:-1],edges[1:]):
            x=a+(pb.mesh.xg+1)*(b-a)/2
            xx=np.linspace(a,b,40)
            d=BarycentricInterpolator(x,f(x,H0,s))(xx)
            for xi in pb.mesh.edges:
                y=-1+(xi+1)*(1+d) if xi<=0 else d+xi*(pb.mesh.Ls-d)/pb.mesh.Ls if xi<=pb.mesh.Ls else xx*0+xi
                ax.plot(xx,y,color="#64748b",lw=.45)
            ax.plot(xx,d,color="#b91c1c",lw=1.2)
        for x in edges:ax.plot([x,x],[-1,pb.mesh.Ls+pb.mesh.Lp],color="#64748b",lw=.4)
        ax.set_ylim(.5,-1)
        ax.set_xlim(edges[0],edges[-1]) if j==0 else ax.set_xlim(-s/2-.15,-s/2+.55)
        ax.set_ylabel("Depth / h")
        ax.set_title(name.capitalize() if j==0 else "Left edge detail")
        if i==2:ax.set_xlabel("Longitudinal position / h")
fig.tight_layout();fig.savefig(HERE/"out"/"mesh_profiles.svg")
