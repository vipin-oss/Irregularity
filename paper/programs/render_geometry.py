"""Textured three-dimensional rendering of the geometry (Fig. 1a): a small z-buffer point-splat renderer.
Scene coordinates (X, Y, V) = (x1, x3, -x2) in units of the layer thickness h; the dip is the exact parabola of the model
(H0 = 0.3 h).  The layer is cut away along the front strip so that the dipped interface is visible.  Textures are
procedural: polycrystalline ceramic grains for the piezoelectric layer, brushed metal for the piezomagnetic substrate."""
import numpy as np
from scipy import ndimage as ndi

AZ, EL = np.deg2rad(-72.0), np.deg2rad(29.0)
RGT = np.array([-np.sin(AZ), np.cos(AZ), 0.0])
UPV = np.array([-np.sin(EL) * np.cos(AZ), -np.sin(EL) * np.sin(AZ), np.cos(EL)])
CAM = np.array([np.cos(EL) * np.cos(AZ), np.cos(EL) * np.sin(AZ), np.sin(EL)])
LIGHT = np.array([0.55, -0.60, 0.80]); LIGHT /= np.linalg.norm(LIGHT)
H0, S, LPHYS, LPML, W, YC, VMIN = 0.3, 6.0, 5.0, 1.4, 2.8, 1.55, -2.0
LX = LPHYS + LPML

def proj(P):
    P = np.asarray(P, float); return P @ RGT, P @ UPV, P @ CAM
DIPSCALE = 2.6   # the depth of the dip is drawn this many times larger than in the model (stated in the caption)
def dip(x): return DIPSCALE * np.where(np.abs(x) <= S / 2, H0 * (1 - 4 * x**2 / S**2), 0.0)

def wavefield(x):
    """schematic guided-wave pattern on the top face: long wavelength before the dip, shorter after it, decaying in the PML"""
    a = np.clip((np.abs(x) - LPHYS) / LPML, 0, 1)
    sm = np.clip((x + S / 2) / S, 0, 1); sm = sm * sm * (3 - 2 * sm)
    k = 2 * np.pi * ((1 - sm) / 1.75 + sm / 1.05)
    phase = np.where(x < 0, 2 * np.pi / 1.75 * x, 2 * np.pi / 1.05 * x + 0.0)
    amp = (1 - sm) * 1.0 + sm * 0.82
    return amp * np.sin(phase) * np.exp(-3.2 * a)

def grains(shape, density, rng, contrast=0.22, edge=0.55):
    """polycrystalline grain texture: random brightness per Voronoi grain plus dark boundaries"""
    seeds = rng.random(shape) < density
    idx = ndi.distance_transform_edt(~seeds, return_distances=False, return_indices=True)
    gid = (idx[0] * shape[1] + idx[1]).astype(np.int64)
    tone = (rng.random(shape) - 0.5)
    t = tone[idx[0], idx[1]] * contrast
    b = np.zeros(shape, bool); b[:-1, :] |= gid[:-1, :] != gid[1:, :]; b[:, :-1] |= gid[:, :-1] != gid[:, 1:]
    b = ndi.gaussian_filter(b.astype(float), 0.7)
    return t - edge * np.clip(b * 1.6, 0, 1) * 0.35

def streaks(shape, rng, sig=(0.6, 14.0), amp=0.10):
    n = ndi.gaussian_filter(rng.standard_normal(shape), sig); n /= n.std() + 1e-9; return amp * n

def speckle(shape, rng, amp=0.03): return amp * ndi.gaussian_filter(rng.standard_normal(shape), 0.6)

def shade(base, tex, nrm, spec=0.0, extra=1.0):
    nrm = nrm / np.linalg.norm(nrm, axis=-1, keepdims=True)
    dif = np.clip(nrm @ LIGHT, 0, 1); hv = LIGHT + CAM; hv = hv / np.linalg.norm(hv); sp = np.clip(nrm @ hv, 0, 1) ** 40
    k = (0.42 + 0.62 * dif)[..., None] * (1 + tex)[..., None] * extra
    rgb = np.asarray(base)[None, None, :] * k + spec * sp[..., None]
    return np.clip(rgb, 0, 1)

def pml_mix(rgb, x, rng_shape):
    """end absorbing layers: desaturate and fade towards grey with a gradient"""
    a = np.clip((np.abs(x) - LPHYS) / LPML, 0, 1)
    a = (a ** 0.8) * 0.78
    grey = np.array([0.80, 0.81, 0.84])
    stripes = 0.04 * np.sin(2 * np.pi * (np.abs(x) - LPHYS) * 7.0) * (a > 0)
    return rgb * (1 - a[..., None]) + grey * a[..., None] + stripes[..., None]

def face(res, fn, ur, vr, rng, kind, size):
    """fn(u, v) -> (P (n,m,3), normal (n,m,3), x for PML mixing); returns points, colours"""
    nu, nv = int(size[0] * res * 1.6) + 2, int(size[1] * res * 1.6) + 2
    u = np.linspace(*ur, nu); v = np.linspace(*vr, nv); U, V = np.meshgrid(u, v, indexing="ij")
    P, N = fn(U, V); sh = U.shape
    if kind == "layer":
        tex = grains(sh, 0.0025, rng) + speckle(sh, rng); base = (0.95, 0.60, 0.26); rgb = shade(base, tex, N, spec=0.10)
    elif kind == "layer_top":
        tex = grains(sh, 0.0035, rng, 0.18) + speckle(sh, rng); base = (0.97, 0.69, 0.35); rgb = shade(base, tex, N, spec=0.18)
        wv = wavefield(P[..., 0]); col = np.where(wv[..., None] > 0, np.array([0.90, 0.12, 0.10]), np.array([0.08, 0.28, 0.92])); al = (0.62 * np.abs(wv) ** 0.9)[..., None]
        rgb = rgb * (1 - al) + col * al * (0.55 + 0.6 * (rgb.mean(-1, keepdims=True)))
    elif kind == "sub_top":
        tex = streaks(sh, rng, (0.6, 10.0), 0.07) + speckle(sh, rng, 0.02); base = (0.30, 0.50, 0.76); rgb = shade(base, tex, N, spec=0.55)
    else:
        tex = streaks(sh, rng) + speckle(sh, rng, 0.02) + grains(sh, 0.0010, rng, 0.07, 0.2); base = (0.20, 0.34, 0.55); rgb = shade(base, tex, N, spec=0.35)
    rgb = pml_mix(rgb, P[..., 0], sh)
    return P.reshape(-1, 3), rgb.reshape(-1, 3)

def render(S_px=170, ss=2, seed=3):
    rng = np.random.default_rng(seed); res = S_px * ss
    faces = []
    # substrate front face y = 0 (cut by the dip)
    def sub_front(U, V): X = U; top = -dip(X); Vv = top + (VMIN - top) * V; P = np.stack([X, 0 * X, Vv], -1); return P, np.broadcast_to([0, -1.0, 0], P.shape)
    faces.append(((-LX, LX), (0, 1), sub_front, "sub", (2 * LX, 2.3)))
    def sub_right(U, V): Y = U; Vv = VMIN + (0 - VMIN) * V; P = np.stack([0 * Y + LX, Y, Vv], -1); return P, np.broadcast_to([1.0, 0, 0], P.shape)
    faces.append(((0, W), (0, 1), sub_right, "sub", (W, 2.1)))
    def interface(U, V):
        X, Y = U, V; Z = -dip(X); P = np.stack([X, Y, Z], -1)
        dz = np.gradient(Z, X[:, 0], axis=0); N = np.stack([-dz, 0 * Z, 0 * Z + 1], -1)
        return P, N
    faces.append(((-LX, LX), (0, YC), interface, "sub_top", (2 * LX, YC)))
    def lay_cut(U, V): X = U; top = -dip(X); Vv = top + (1.0 - top) * V; P = np.stack([X, 0 * X + YC, Vv], -1); return P, np.broadcast_to([0, -1.0, 0], P.shape)
    faces.append(((-LX, LX), (0, 1), lay_cut, "layer", (2 * LX, 1.4)))
    def lay_top(U, V): P = np.stack([U, V, 0 * U + 1.0], -1); return P, np.broadcast_to([0, 0, 1.0], P.shape)
    faces.append(((-LX, LX), (YC, W), lay_top, "layer_top", (2 * LX, W - YC)))
    def lay_right(U, V): Y = U; Vv = 0 + 1.0 * V; P = np.stack([0 * Y + LX, Y, Vv], -1); return P, np.broadcast_to([1.0, 0, 0], P.shape)
    faces.append(((YC, W), (0, 1), lay_right, "layer", (W - YC, 1.0)))
    # screen extent
    corners = np.array([[x, y, z] for x in (-LX, LX) for y in (0, W) for z in (VMIN, 1.6)])
    cu, cw, _ = proj(corners); u0, u1, w0, w1 = cu.min() - 0.15, cu.max() + 0.15, cw.min() - 0.1, cw.max() + 0.15
    Wp, Hp = int((u1 - u0) * res) + 1, int((w1 - w0) * res) + 1
    zbuf = np.full((Hp, Wp), -1e9, np.float32); img = np.ones((Hp, Wp, 3), np.float32)
    for ur, vr, fn, kind, size in faces:
        Pf, C = face(res, lambda U, V, fn=fn: fn(U, V), ur, vr, rng, kind, size)
        # exposed substrate and the substrate fades into the half-space towards its lower edge
        if kind in ("sub",):
            fade = np.clip((Pf[:, 2] - VMIN) / 0.9, 0, 1) ** 0.8; C = C * fade[:, None] + (1 - fade[:, None]) * 1.0
        u, w, d = proj(Pf); px = ((u - u0) * res).astype(int); py = ((w1 - w) * res).astype(int)
        ok = (px >= 0) & (px < Wp) & (py >= 0) & (py < Hp); px, py, d, C = px[ok], py[ok], d[ok], C[ok]
        o = np.argsort(d, kind="stable")
        tmpd = np.full((Hp, Wp), -1e9, np.float32); tmpc = np.zeros((Hp, Wp, 3), np.float32)
        tmpd[py[o], px[o]] = d[o]; tmpc[py[o], px[o]] = C[o]
        m = tmpd > zbuf; zbuf[m] = tmpd[m]; img[m] = tmpc[m]
    # box-filter down to the output resolution
    img = img[: (Hp // ss) * ss, : (Wp // ss) * ss].reshape(Hp // ss, ss, Wp // ss, ss, 3).mean((1, 3))
    return np.clip(img, 0, 1), (u0, u1, w0, w1)
