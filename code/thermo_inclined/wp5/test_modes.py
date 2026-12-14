"""WP5 task 1 checks: partial-wave roots vs the 6-field SAFE, heat off and heat on.  -> out/test_modes.txt"""
from common5 import *
from thermal import *
from safe6 import thermal_modes
P = Log("test_modes.txt", "local thermal modes: exact partial-wave solver vs independent 6-field SAFE")
for case, d in (("x12", 0.0), ("x12", 0.3), ("x34", 0.0)):
    pb = Problem(case, SCAN); L = Local(pb, 0.3, nd=11)
    labs = [INC[case], PARTNER[case]]; kg = np.array([L.kf(d)[L.modes.index(m)] for m in labs])
    off = [k_exact(pb.Om, d, k, *media("A"), dict(law="fourier"))[0] for k in kg]
    s_off = thermal_modes(pb.Om, d, *media("A"), dict(law="fourier"), kg)
    P(f"{case} d {d}: heat off, partial-wave k h " + ", ".join(f"{k.real:.10f}" for k in off)
      + f"; max |SAFE6 - exact|/k {max(abs(a-b)/abs(b) for a, b in zip(s_off, off)):.1e}; |SAFE p5 (WP4) - exact|/k {max(abs(a-b)/abs(b) for a, b in zip(kg, off)):.1e}")
    for setn, name in (("A", "Fourier"), ("B", "LS")):
        om = pb.Om*CL/1e-6; m = law(name, om)
        on = [k_exact(pb.Om, d, k.real, *media(setn, thermal=True), m)[0] for k in off]
        dk = np.array(on) - np.array(off)
        for h0 in (0.004, 0.001):
            s_on = thermal_modes(pb.Om, d, *media(setn, thermal=True), m, off, h0=h0)
            s0_ = thermal_modes(pb.Om, d, *media(setn), dict(law="fourier"), off, h0=h0)
            ds = s_on - s0_
            P(f"   set {setn} {name}: dk/k exact " + ", ".join(f"{(v/k.real).real:+.3e}{(v/k.real).imag:+.3e}i" for v, k in zip(dk, off))
              + f" | SAFE6 (h0 {h0}) " + ", ".join(f"{(v/k.real).real:+.3e}{(v/k.real).imag:+.3e}i" for v, k in zip(ds, off))
              + f" | rel. diff {max(abs(ds-dk)/abs(dk)):.1e}")
    # static prestress
    tL, tS = media("A", dT=100.0)
    pre = [k_exact(pb.Om, d, k.real, tL, tS, dict(law="fourier"))[0] for k in off]
    s_pre = thermal_modes(pb.Om, d, tL, tS, dict(law="fourier"), pre)
    P(f"   dT 100 K prestress s0 = {tL['s0']/1e6:.2f} MPa: dk/k exact " + ", ".join(f"{((a-b)/b).real:+.4e}" for a, b in zip(pre, off))
      + f" | SAFE6 " + ", ".join(f"{((a-b)/b).real:+.4e}" for a, b in zip(s_pre, s_off)))
