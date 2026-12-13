"""Material constants exactly as in Table 1 of Liu et al., J. Sound Vib. 315 (2008) 146-156.
Units SI. Magnetic permeability of PZT-4 and PZT-7 taken as that of BaTiO3 (as in the paper)."""
BaTiO3 = dict(c44=44e9, rho=5.7e3, eps11=9.82e-9, mu11=5e-6, e15=11.4, h15=0.0)
PZT4 = dict(c44=25.6e9, rho=7.5e3, eps11=6.46e-9, mu11=5e-6, e15=12.7, h15=0.0)
PZT7 = dict(c44=25e9, rho=7.8e3, eps11=17.1e-9, mu11=5e-6, e15=13.5, h15=0.0)
CoFe2O4 = dict(c44=45.3e9, rho=5.3e3, eps11=0.08e-9, mu11=157e-6, e15=0.0, h15=550.0)
# Terfenol-D: Table 1 prints k11 = "15.04 x 10^7" in units of 1e-9 C^2/(N m^2), i.e. 0.1504 (a conductor-like value).
TerfenolD = dict(c44=5.99e9, rho=9.23e3, eps11=15.04e7 * 1e-9, mu11=3.97e-6, e15=0.0, h15=167.66)
