"""Hansen & Travis (1974) reference-column normalized Rayleigh cross sections.

Reference hydrostatic columns are converted into cross sections per molecule,
then used with the *actual* Mars species columns. See SOURCE-NOTE.md.
"""
import numpy as np
U=1.66053906660e-27  # kg per unified atomic mass unit
P_EARTH=101325.
P_VENUS=93*101325.
G_EARTH=9.80665
G_VENUS=8.70
M_EARTH=28.9644*U
M_VENUS=44.*U
H2O_FACTOR=.7578
def cross_sections(w_um):
    lam=np.asarray(w_um,dtype=float); L=lam**-2
    # Analytic λ fits, extrapolated into assigned SW where source numerical fit domain is not established.
    tau_air=.008569*L**2*(1+.0113*L+.00013*L*L)
    tau_co2=1.527*L**2*(1+.013*L)
    sig_air=tau_air*G_EARTH*M_EARTH/P_EARTH*1.e4
    sig_co2=tau_co2*G_VENUS*M_VENUS/P_VENUS*1.e4
    return sig_co2,sig_air,H2O_FACTOR*sig_air
