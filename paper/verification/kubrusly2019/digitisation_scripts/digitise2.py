"""Digitise Kubrusly et al. (2019) Figs 12-13 (accepted manuscript, WRAP 110381) from 2x screen renderings.
Step 1: symbols by template match near the nominal taper lengths l/lambda = d cot(alpha)/lambda.
Step 2: symbols blanked, then curves traced column by column by grey level (grey solid: 128-180; black dashed: <95)."""
import json, numpy as np
from PIL import Image
D = "/home/claude/digitise/"
CAL = {
 "fig12a": dict(x0=228.5, x5=1150.5, y0=590.5, yr=44.5,  vr=0.5, top=44.5, leg=(870, 1125, 40, 180)),
 "fig12b": dict(x0=228.5, x5=1153.5, y0=590.5, yr=70.5,  vr=1.0, top=44.5, leg=(650, 945, 140, 250)),
 "fig13a": dict(x0=208.0, x5=1163.5, y0=604.0, yr=57.0,  vr=1.0, top=30.5, leg=(810, 1075, 310, 445)),
 "fig13b": dict(x0=217.5, x5=1173.5, y0=604.0, yr=276.5, vr=0.4, top=30.5, leg=(870, 1150, 30, 170)),
}
SYMX = {"fig12": [0.0, 0.1400, 0.2000, 1.1343], "fig13": [0.0, 0.4201, 0.6000, 0.8569, 1.0392, 1.2867, 3.4028]}
def cal(c):
    sx = (c["x5"] - c["x0"]) / 5.0; sy = (c["y0"] - c["yr"]) / c["vr"]
    return (lambda X: (X - c["x0"]) / sx), (lambda Y: (c["y0"] - Y) / sy), (lambda x: c["x0"] + x * sx), (lambda v: c["y0"] - v * sy), sx, sy
def load(n): return np.asarray(Image.open(D + n + ".png").convert("L")).astype(float)
def find_symbols(name):
    c = CAL[name]; g = load(name); H, W = g.shape; px2x, px2v, x2px, v2px, sx, sy = cal(c)
    ang = np.linspace(0, 2*np.pi, 96, endpoint=False); res = {"open": [], "filled": []}
    yy0, xx0 = np.mgrid[-4:5, -4:5]; disk = (yy0**2 + xx0**2) <= 16
    for xs in SYMX[name[:5]]:
        X0 = x2px(xs); best = (-9,)
        for cx in np.arange(X0 - 8, X0 + 8.1, 0.5):
            for cy in np.arange(c["top"] + 8, c["y0"] + 2, 0.5):
                for r in (10.0, 11.0, 12.0, 13.0):
                    yy = np.clip((cy + r*np.sin(ang)).round().astype(int), 0, H-1); xx = np.clip((cx + r*np.cos(ang)).round().astype(int), 0, W-1)
                    v = g[yy, xx]; s = np.mean((v > 120) & (v < 185)) - 0.5*np.mean(v < 95)
                    if s > best[0]: best = (s, cx, cy, r)
        res["open"].append(dict(x_nominal=xs, cx=best[1], cy=best[2], r=best[3], score=float(best[0])))
        best = (-9,)
        for cx in np.arange(X0 - 6, X0 + 6.1, 0.5):
            for cy in np.arange(c["top"] + 8, c["y0"] + 2, 0.5):
                Y, Xc = int(round(cy)), int(round(cx))
                if Y - 4 < 0 or Y + 5 > H: continue
                s = np.mean(g[Y-4:Y+5, Xc-4:Xc+5][disk] < 80)
                if s > best[0]: best = (s, cx, cy, 4.0)
        res["filled"].append(dict(x_nominal=xs, cx=best[1], cy=best[2], r=best[3], score=float(best[0])))
    for kind, cls in (("open", lambda v: (v > 120) & (v < 185)), ("filled", lambda v: v < 95)):
        for s in res[kind]:
            col = g[:, int(round(s["cx"]))]; up = dn = int(round(s["cy"]))
            while up > 0 and cls(col[up-1]): up -= 1
            while dn < H-1 and cls(col[dn+1]): dn += 1
            half = max(s["cy"] - up, dn - s["cy"])
            s["x_dig"] = px2x(s["cx"]); s["y"] = px2v(s["cy"])
            s["bar_half"] = half / sy if (kind == "filled" and half > s["r"] + 1.5) else None
    return res
def runs(m):
    out = []; i = 0; n = len(m)
    while i < n:
        if m[i]:
            j = i
            while j < n and m[j]: j += 1
            out.append((i, j)); i = j
        else: i += 1
    return out
def trace(name, syms, start_v):
    c = CAL[name]; g = load(name).copy(); H, W = g.shape; px2x, px2v, x2px, v2px, sx, sy = cal(c)
    for s in syms["open"]:
        yy, xx = np.mgrid[0:H, 0:W]; g[(yy - s["cy"])**2 + (xx - s["cx"])**2 <= (s["r"] + 4)**2] = 255
    for s in syms["filled"]:
        hb = (s["bar_half"] or 0) * sy + 7
        g[int(s["cy"] - hb):int(s["cy"] + hb) + 1, int(s["cx"] - 12):int(s["cx"] + 13)] = 255
    ticks = [x2px(t) for t in np.arange(0, 5.01, 0.1)]
    out = {}
    for kind, lo, hi, v0 in (("grey", 128, 180, start_v[0]), ("black", 0, 95, start_v[1])):
        prevY = v2px(v0); pts = []; miss = 0
        for X in range(int(c["x0"]) + 3, int(c["x5"]) - 2):
            if min(abs(X - t) for t in ticks) < 2.6: continue
            col = g[:, X]; m = (col >= lo) & (col <= hi)
            m[:int(c["top"] + 4)] = False; m[int(c["y0"]) - 1:] = False
            if c["leg"][0] - 2 <= X <= c["leg"][1] + 2: m[c["leg"][2]:c["leg"][3]] = False
            rr = [r for r in runs(m) if r[1] - r[0] >= 2]
            if kind == "grey":
                rr = [r for r in rr if not ((col[max(r[0]-2, 0):r[0]] < 95).any() or (col[r[1]:r[1]+2] < 95).any())]
            if not rr: continue
            cand = []
            for a, b in rr:
                w = 255 - col[a:b]; cand.append((np.arange(a, b) * w).sum() / w.sum())
            Y = min(cand, key=lambda y: abs(y - prevY))
            if abs(Y - prevY) > 30 and pts:
                miss += 1
                if miss < 6: continue
            miss = 0
            pts.append((px2x(X), px2v(Y))); prevY = Y
        out[kind] = pts
    return out
if __name__ == "__main__":
    import sys
    START = {"fig12a": (0.45, 0.16), "fig12b": (0.51, 0.15), "fig13a": (0.54, 0.17), "fig13b": (0.54, 0.19)}
    allr = {}
    for name in CAL:
        import os; fn=f'/home/claude/dscripts/{name}_sym.json'
        syms = json.load(open(fn)) if os.path.exists(fn) else find_symbols(name); json.dump(syms, open(fn,'w')); cur = trace(name, syms, START[name]); allr[name] = dict(symbols=syms, curves=cur)
        print(name, {k: (len(v), round(v[0][0], 3), round(v[-1][0], 3)) for k, v in cur.items()}, flush=True)
    json.dump(allr, open("/home/claude/dscripts/digitised2.json", "w"))
