import numpy as np

# Inputs
U   = 52.0       # freestream velocity [m/s]
c   = 1.0        # chord [m]
nu  = 8.67e-6    # kinematic viscosity [m^2/s]
yplus_target = 1.0
growth = 1.15    # cell growth ratio in the boundary layer

Re = U * c / nu
Cf = 0.026 / Re**(1/7)              # turbulent flat-plate skin friction
u_tau = np.sqrt(0.5 * Cf * U**2)    # friction velocity
y = yplus_target * nu / u_tau       # wall distance for target y+

delta = 0.37 * c / Re**0.2          # boundary layer thickness at trailing edge
h = y                               # first cell height
n_layers = np.log(1 + delta * (growth - 1) / h) / np.log(growth)

print(f"Re          = {Re:.3e}")
print(f"Cf          = {Cf:.5f}")
print(f"u_tau       = {u_tau:.3f} m/s")
print(f"first cell  = {h:.2e} m")
print(f"BL thickness= {delta:.4f} m")
print(f"layers      = {int(np.ceil(n_layers))} (growth {growth})")
