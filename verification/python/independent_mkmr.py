"""Independent check of the MKMR swiss-cheese hole by inversion of the shell energy integral (NumPy/SciPy).

Section sec:dust (MKMR example) and prop:dust (c). No evolution ODE is integrated: on each shell the time since the
initial slice is the integral of dR/v with v^2 = H^2 + 2m(1/y - 1), which is inverted by Newton's method on
48-point Gauss-Legendre quadratures; R', R'' follow by implicit differentiation. The tables written by
wolfram/example_mkmr.wl (data/mkmr_slices.json, NDSolve evolution) are compared point by point, and the numbers
printed in the paper are recomputed. Units of MKMR (lengths in 2857 Mpc, densities in rho_C0).
Legacy name in the working tree: audit_codex/MKM/verifica.py.
"""
import json
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lib"))
from degua_results import Recorder, data_dir  # noqa: E402

rec = Recorder("independent_mkmr")

rh, sigma, rm, eps, amplitude, hb = .042, .0042, .037, .0025, 50.59, 10/3
nodes, weights = leggauss(48)
nodes, weights = (nodes+1)/2, weights/2

def density(x, amplitude=amplitude):
    return eps+amplitude*np.exp(-((x-rm)/sigma)**2/2)

def mass_parameters(r, amplitude):
    # m = M/r³; differentiating the integral over the fixed interval avoids
    # cancellation between the local and mean density near the origin.
    x = r[...,None]*nodes
    w = -(x-rm)/sigma**2
    gauss = amplitude*np.exp(-((x-rm)/sigma)**2/2)
    return [(2/3)*np.sum(v*weights,axis=-1) for v in (
        density(x,amplitude)*nodes**2,
        gauss*w*nodes**3,
        gauss*(w*w-1/sigma**2)*nodes**4)]

def slice_values(radius, time, amplitude=amplitude):
    r = np.asarray(radius)
    m, mr, mrr = mass_parameters(r, amplitude)
    dt = time+.8
    y = np.full_like(r,1+hb*dt,dtype=float)
    # t-tbar = integral from 1 to y of 1/v(z,m), v² = Hb² + 2m(1/z-1).
    for _ in range(15):
        z = 1+(y[...,None]-1)*nodes
        g = 1/z-1
        speed = np.sqrt(hb**2+2*m[...,None]*g)
        v = np.sqrt(hb**2+2*m*(1/y-1))
        change = ((y-1)*np.sum(weights/speed,axis=-1)-dt)*v
        y -= change
        if np.max(np.abs(change))<2e-14:
            break
    else:
        raise ArithmeticError("energy integral did not converge")
    z = 1+(y[...,None]-1)*nodes
    g = 1/z-1
    speed = np.sqrt(hb**2+2*m[...,None]*g)
    end_g = 1/y-1
    v = np.sqrt(hb**2+2*m*end_g)
    Fm = -(y-1)*np.sum(weights*g/speed**3,axis=-1)
    Fmm = 3*(y-1)*np.sum(weights*g*g/speed**5,axis=-1)
    Fym = -end_g/v**3
    Fyy = m/(y*y*v**3)
    ym = -v*Fm
    ymm = -v*(Fmm+2*Fym*ym+Fyy*ym*ym)
    vm = (end_g-m*ym/y**2)/v
    R = r*y
    Rp = y+r*ym*mr
    Rpp = 2*ym*mr+r*(ymm*mr**2+ym*mrr)
    Ht, Hl = v/y,(v+r*vm*mr)/Rp
    e = hb*hb/2-m
    E = r*r*e
    Ep = 2*r*e-r*r*mr
    Epp = 2*e-4*r*mr-r*r*mrr
    # Expressions with the factors of r cancelled.
    U = -2*e/y**2
    T = -(2*e-r*mr)/(y*Rp)
    dk = U-T
    c6 = -(U+2*T)/24
    Uprime = 2*mr/y**2+4*e*ym*mr/y**3
    Tprime = (3*mr+r*mrr)/(y*Rp)+(2*e-r*mr)*(ym*mr*Rp+y*Rpp)/(y*Rp)**2
    AA = 3*dk+R*(Uprime-Tprime)/Rp
    c7 = np.sqrt(1+2*E)*(AA+4*dk)/(60*R)
    rho = density(r,amplitude)/(y*y*Rp)
    contrast = 3*m/y**3-(2/3)*rho
    kinetic = Ht*(Hl-Ht)
    # Both terms contain r*m'. Cancel it to extend the fraction at their zeros.
    contrast_factor = (3*m*ym-y)/(y**3*Rp)
    kinetic_factor = v*(vm*y-v*ym)/(y*y*Rp)
    share = np.abs(kinetic_factor)/(np.abs(contrast_factor)+np.abs(kinetic_factor))
    physical_c6 = -((8/3)*rho-2*Ht*(Ht+2*Hl))/48
    residual = (np.max(np.abs(c6-physical_c6)), np.max(np.abs(dk-contrast-kinetic)))
    return dict(R=R,Rp=Rp,y=y,c6=c6,c7=c7,dk=dk,A=AA,rho=rho,
                contrast=contrast,kinetic=kinetic,share=share,energy=E,v=v,
                integrand=physical_c6*R**2*Rp,residual=residual)

def extrema(r, values, time, key, sign=1, amplitude=amplitude):
    i = np.argmin(sign*values)
    if i in (0,len(r)-1):
        return values[i],r[i]
    f = lambda x: sign*slice_values(x,time,amplitude)[key]
    fit = minimize_scalar(f,bounds=(r[i-1],r[i+1]),method="bounded",
                          options={"xatol":1e-14})
    return sign*fit.fun,fit.x

def roots(r, v, time, key, amplitude):
    idx = np.flatnonzero(v[1:]*v[:-1]<0)
    return [brentq(lambda x:slice_values(x,time,amplitude)[key],r[i],r[i+1],xtol=2e-15)
            for i in idx if r[i]>.0001]

def cumulative(r,f):
    return f[0]*r[0]/3+np.r_[0,np.cumsum((f[1:]+f[:-1])*np.diff(r)/2)]


amplitude_exact = (25-eps)/(3*np.sum(np.exp(-((rh*nodes-rm)/sigma)**2/2)*nodes**2*weights))
jump = (density(rh)-25)/25
e1 = -(amplitude*np.exp(-rm**2/(2*sigma**2))*rm/sigma**2)/6
energy_boundary = slice_values(rh, -.8)["energy"]
rec.check("mkmr_ind.matching_defects", "sec:dust (MKMR example)", "diagnostic",
          bool(round(amplitude_exact*1e4) == 505797 and round(energy_boundary/1e-6) == -2 and round(jump*1e4) == -36
               and round(10*e1/1e-13) == -25),
          dict(A_exact=amplitude_exact, E_rh=energy_boundary, jump=jump, e1=e1))

# ---- tables of the Wolfram example (NDSolve) against the energy-integral inversion ----
tables = json.loads((data_dir()/"mkmr_slices.json").read_text())
errors, residuals = {}, []
for key, time, fields in (("initial", -.8, ["rho", "c6", "c7", "dk", "A"]),
                          ("t=-0.4", -.4, ["y", "rho", "c6", "c7", "dk", "contrast", "kinetic", "A"]),
                          ("t=0", 0., ["y", "rho", "c6", "c7", "dk", "contrast", "kinetic", "A"])):
    tab = np.array(tables[key], dtype=float)
    cmp = slice_values(tab[:, 0], time)
    residuals.append(max(cmp["residual"]))
    errors[key] = float(np.max(np.abs(tab[:, 1:]-np.column_stack([cmp[f] for f in fields]))))
rec.check("mkmr_ind.table_agreement", "sec:dust (MKMR example)", "diagnostic",
          bool(max(errors.values()) < 2e-7 and max(residuals) < 2e-9), dict(max_abs_difference=errors, identity_residual=max(residuals)))

# ---- radii printed in the paper (first zero away from the centre) ----
r = np.linspace(rh/16000, rh, 16000)
found = {}
for time in (-.8, -.4, 0.):
    val = slice_values(r, time)
    found[time] = (roots(r, val["c6"], time, "c6", amplitude)[0], roots(r, val["A"], time, "A", amplitude)[0])
rec.check("mkmr_ind.c6_zeros", "sec:dust (MKMR example)", "diagnostic",
          [round(found[t][0]*1e6) for t in (-.8, -.4, 0.)] == [32013, 31780, 31596], {t: found[t][0] for t in found})
rec.check("mkmr_ind.A_zeros", "sec:dust (MKMR example)", "diagnostic",
          bool(abs(found[-.8][1]-rm) < 1e-12) and [round(found[t][1]*1e6) for t in (-.4, 0.)] == [36754, 36610],
          {t: found[t][1] for t in found})

# ---- shear share and cumulative Gauss law on the grid of the paper (step r_h/400) ----
grid = np.linspace(rh/400, rh, 400)
shares, gauss = [], []
for time in (-.4, 0.):
    vv = slice_values(grid, time)
    shares.append(float(np.max(vv["share"])))
    fine = cumulative(grid, vv["integrand"])[::2]
    coarse = cumulative(grid[::2], vv["integrand"][::2])
    reference = (vv["R"]*vv["energy"]/12)[::2]
    gauss.append(float(np.max(np.abs(fine+(fine-coarse)/3-reference))/np.max(np.abs(reference))))
rec.check("mkmr_ind.shear_share", "sec:dust (MKMR example)", "diagnostic", [round(100*s) for s in shares] == [46, 57], shares)
rec.check("mkmr_ind.gauss_cumulative", "prop:dust (MKMR example)", "diagnostic",
          max(gauss) < 1e-8 and round(max(gauss)*1e9) == 4, gauss)

# ---- local length scale today at the minimum of R' ----
today = slice_values(r, 0.)
i = int(np.argmin(today["Rp"]))
scale = today["Rp"][i]*sigma/np.sqrt(1+2*today["energy"][i])*2857
rec.check("mkmr_ind.local_scale_today", "sec:dust (MKMR example)", "diagnostic", bool(round(10*scale) == 14), scale)

# ---- boundary layer: the jump persists after exact compensation, and C6 has an outer zero inside the last 0.1% of
#      the hole on every slice, for both amplitudes ----
outer = {}
for amp in (amplitude, amplitude_exact):
    for time in (-.8, -.4, 0.):
        val = slice_values(r, time, amp)
        found_roots = roots(r, val["c6"], time, "c6", amp)
        outer[(round(amp, 6), time)] = found_roots
jump_exact = (density(rh, amplitude_exact)-25)/25
rec.check("mkmr_ind.outer_zero_and_persistent_jump", "sec:dust (MKMR example)", "diagnostic",
          bool(round(jump_exact*1e4) == -38 and all(len(z) == 2 and 0 < rh-z[1] < 1e-3*rh for z in outer.values())),
          {"jump_exact_compensation": jump_exact, "c6_zeros": {str(k): v for k, v in outer.items()}})
rec.finish()
