"""Compact SVG of the pilot element meshes, including edge detail."""
from shapes import *
from scipy.interpolate import BarycentricInterpolator
pb=problem(omega=4.956508);sl=9.915;s=sl/pb.kt_ref
W,H=1000,690
parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
       '<rect width="100%" height="100%" fill="white"/>',
       '<style>text{font:14px Arial;fill:#111827}.heading{font:bold 16px Arial}</style>']
for i,name in enumerate(SHAPES):
    e=core.half_edges(s,pb.cfg,grade=(4,.5) if name=="elliptic" else None)
    edges=np.r_[e,-e[-2::-1]];f=profile(name)
    for j in range(2):
        left=70+j*480;top=42+i*225;ww=410;hh=170
        xmin,xmax=(edges[0],edges[-1]) if j==0 else (-s/2-.12,-s/2+.55)
        ymin,ymax=-1.,.65
        X=lambda x:left+(x-xmin)/(xmax-xmin)*ww
        Y=lambda y:top+(y-ymin)/(ymax-ymin)*hh
        clip=f"c{i}{j}"
        parts.append(f'<clipPath id="{clip}"><rect x="{left}" y="{top}" width="{ww}" height="{hh}"/></clipPath>')
        paths=[];iface=[]
        for a,b in zip(edges[:-1],edges[1:]):
            if b<xmin or a>xmax:continue
            nodes=a+(pb.mesh.xg+1)*(b-a)/2
            xx=np.linspace(max(a,xmin),min(b,xmax),9)
            d=BarycentricInterpolator(nodes,f(nodes,H0,s))(xx)
            def line(y):
                return "M"+"L".join(f"{X(x):.2f},{Y(v):.2f}" for x,v in zip(xx,y))
            for xi in pb.mesh.edges:
                if xi>1.0:continue
                y=-1+(xi+1)*(1+d) if xi<=0 else d+xi*(pb.mesh.Ls-d)/pb.mesh.Ls
                paths.append(line(y))
            iface.append(line(d))
        for x in edges:
            if xmin<=x<=xmax:paths.append(f"M{X(x):.2f},{top}V{top+hh}")
        parts.append(f'<g clip-path="url(#{clip})" fill="none"><path d="{"".join(paths)}" stroke="#94a3b8" stroke-width=".65"/><path d="{"".join(iface)}" stroke="#b91c1c" stroke-width="2"/></g>')
        parts.append(f'<rect x="{left}" y="{top}" width="{ww}" height="{hh}" fill="none" stroke="#64748b"/>')
        parts.append(f'<text class="heading" x="{left}" y="{top-12}">{name.capitalize() if j==0 else "Left edge detail"}</text>')
        parts.append(f'<text x="{left}" y="{top+hh+19}">{xmin:.2f}</text><text x="{left+ww}" y="{top+hh+19}" text-anchor="end">{xmax:.2f}</text>')
        for y in (-1.,0.,.5):
            parts.append(f'<text x="{left-8}" y="{Y(y)+4:.2f}" text-anchor="end">{y:g}</text>')
parts.append('<text x="500" y="682" text-anchor="middle">Longitudinal position / h; depth / h on vertical axes</text></svg>')
(HERE/"out"/"mesh_profiles.svg").write_text("\n".join(parts),encoding="utf-8")
