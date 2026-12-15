import argparse
import numpy as np
import scipy as sp

"""
Parameters for the pancake collapse test.
delta_ini and aexp_ini must match the &INIT_PARAMS values of the run.
In 2D each plane wave has an integer wave vector k (one wavelength 1/|k| along k),
so its sheet is tilted with respect to the grid unless k is along an axis.
Several waves add up: --k 1,0 0,1 gives two perpendicular waves aligned with the grid,
whose collapse is nearly circular at the box centre where they cross.
"""
parser = argparse.ArgumentParser(description="Particle ICs (ic_part) for the pancake test")
parser.add_argument("--delta_ini", type=float, default=0.1, help="perturbation amplitude at aexp_ini")
parser.add_argument("--aexp_ini", type=float, default=0.01, help="starting expansion factor")
parser.add_argument("--n", type=int, default=None, help="particles per dimension (default 1024 in 1D, 256 in 2D)")
parser.add_argument("--ndim", type=int, default=1, choices=[1, 2], help="number of dimensions")
parser.add_argument("--k", type=str, nargs="+", default=["1,1"], help="2D integer wave vectors kx,ky, one per wave")
args = parser.parse_args()

omega_m = 0.3
omega_l = 0.7
n = args.n
if n is None:
    n = 1024 if args.ndim == 1 else 256
del_ini = args.delta_ini
aexp_ini = args.aexp_ini

def fy(a):
    """
    Integrand for the integral
    """
    y=omega_m*(1.0/a-1.0) + omega_l*(a*a-1.0) + 1.0
    return 1.0/y**1.5

def d1(a):
    """
    Computes the linear growing mode D1 in a FRW universe.
    """
    y = omega_m * (1.0 / a - 1.0) + omega_l * (a**2 - 1.0) + 1.0
    y12 = np.sqrt(y)
    integral, error = sp.integrate.quad(fy,1e-6,a)
    result = y12 / a * integral
    return result

def fpeebl(a):
    """
    Computes the Pebbles growth factor f = d log D1 / d log a.
    """
    y = omega_m * (1.0 / a - 1.0) + omega_l * (a**2 - 1.0) + 1.0
    fact, error = sp.integrate.quad(fy,1e-6,a)
    result = (omega_l * a**2 - 0.5 * omega_m / a) / y - 1.0 + a * fy(a) / fact
    return result

xf = np.linspace(0, 1, n+1)
xp = 0.5 * ( xf[:-1] + xf[1:] )

vfact = fpeebl(aexp_ini) * aexp_ini * np.sqrt( omega_m / aexp_ini + omega_l *aexp_ini**2 )

if args.ndim == 1:
    disp = del_ini * np.sin( 2 * np.pi * xp ) / ( 2 * np.pi )
    vp = del_ini * vfact * np.sin( 2 * np.pi * xp ) / ( 2 * np.pi )
    mp = np.ones(n) / n
    xp = xp + disp - 0.5
    data = np.column_stack((xp, vp, mp))

else:
    x, y = np.meshgrid(xp, xp, indexing="ij")
    x = x.ravel()
    y = y.ravel()
    dx = np.zeros(n * n)
    dy = np.zeros(n * n)
    for k in args.k:
        kx, ky = [int(c) for c in k.split(",")]
        k2 = kx**2 + ky**2
        # Zel'dovich displacement psi = -delta_ini k sin(phi) / (2 pi |k|^2), with phi = 2 pi k.(x - 1/2),
        # so that -div(psi) = delta_ini cos(phi): the densest sheet goes through the box centre, as in 1D
        amp = -del_ini * np.sin( 2 * np.pi * (kx * (x - 0.5) + ky * (y - 0.5)) ) / ( 2 * np.pi * k2 )
        dx = dx + kx * amp
        dy = dy + ky * amp
    vx = vfact * dx
    vy = vfact * dy
    mp = np.ones(n * n) / (n * n)
    # Periodic wrap, then centre on the box
    x = np.mod(x + dx, 1.0) - 0.5
    y = np.mod(y + dy, 1.0) - 0.5
    data = np.column_stack((x, y, vx, vy, mp))

np.savetxt( "ic_part", data, fmt="%.10e", delimiter="  " )
