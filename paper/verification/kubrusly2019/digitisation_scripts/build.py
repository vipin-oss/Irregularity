import json, numpy as np, sys
sys.path.insert(0, "/home/claude/dscripts")
from digitise import *
from PIL import Image, ImageDraw
START = {"fig12a": (0.45, 0.16), "fig12b": (0.51, 0.15), "fig13a": (0.54, 0.17), "fig13b": (0.54, 0.19)}
final = {}
for name in CAL:
    raw = json.load(open(f"{name}_raw.json")); fig = name[:5]
    out = {}
    for k, s0 in zip(("grey", "black"), START[name]):
        pts = [p for p in raw[k] if not p[5]]
        tr = track([(p[0], p[1], p[2], p[3]) for p in pts], s0)
        out[k] = tr
    sy = {"open": symbols(name, SYMX[fig], "open"), "filled": symbols(name, SYMX[fig], "filled")}
    final[name] = dict(curves={k: [(p[0], p[1]) for p in v] for k, v in out.items()}, symbols=sy)
    # overlay
    im = Image.open(D + name + ".png").convert("RGB"); dr = ImageDraw.Draw(im)
    for k, colr in (("grey", (0, 160, 255)), ("black", (255, 0, 0))):
        for p in out[k]: dr.point((p[2], p[3]), fill=colr)
    px2x, px2v, x2px, v2px, sx, syy = cal(CAL[name])
    for kind, colr in (("open", (0, 200, 0)), ("filled", (255, 0, 255))):
        for s in sy[kind]:
            X, Y = x2px(s["x_dig"]), v2px(s["y"]); dr.ellipse((X-4, Y-4, X+4, Y+4), outline=colr, width=2)
    im.save(f"/home/claude/dscripts/{name}_overlay.png")
    for kind in sy:
        print(name, kind, [(round(s["x_dig"],3), round(s["y"],3), round(s["score"],2), None if s["bar_half"] is None else round(s["bar_half"],3)) for s in sy[kind]])
json.dump(final, open("digitised.json", "w"))
