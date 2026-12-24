"""First-order feasibility check: acoustophoretic focusing/steering of Y-90 microspheres
inside a microcatheter tip (half-wave standing wave across the lumen, Gor'kov force,
Stokes drag, slit-Poiseuille axial flow). Planar 1D approximation."""
import numpy as np, csv, json, sys
out = sys.argv[1]
rho_f, c_f, eta = 998.0, 1482.0, 1.0e-3            # injectate (water/D5W/saline), 20-25 C
beta_f = 1/(rho_f*c_f**2)
ID = 0.021*25.4e-3                                  # 0.021-inch microcatheter lumen
w = ID; R = ID/2
f = c_f/(2*w)                                       # half-wave resonance across lumen
k = 2*np.pi*f/c_f
spheres = {                                         # name: (diameter m, density, compressibility 1/Pa)
 "TheraSphere glass 25um": (25e-6, 3200, 1/40e9),
 "SIR-Spheres resin 20um": (20e-6, 1600, 2.2e-10),
 "SIR-Spheres resin 32um": (32e-6, 1600, 2.2e-10),
 "SIR-Spheres resin 60um": (60e-6, 1600, 2.2e-10),
 "Luo2025 PMMA 100um":     (100e-6, 1180, 1/5.8e9),
}
def phi(rho_p, beta_p):
    rt = rho_p/rho_f
    return ((5*rt-2)/(2*rt+1) - beta_p/beta_f)/3
def pa(E): return np.sqrt(4*rho_f*c_f**2*E)          # pressure amplitude for energy density E

def simulate(d, rho_p, beta_p, E, Q_ml_min, L, x0=None, n=2001, band=25e-6):
    a = d/2
    Phi = phi(rho_p, beta_p)
    Umean = (Q_ml_min*1e-6/60)/(np.pi*R**2)
    if x0 is None: x0 = w/2
    # particle centres start uniformly across lumen (excluding a radius from each wall)
    x = np.linspace(a, w-a, n); z = np.zeros(n); done = np.zeros(n, bool)
    Fmax = 4*np.pi*Phi*k*a**3*E
    drag = 6*np.pi*eta*a
    vmax = Fmax/drag
    dt = 2e-5
    tmax = 5.0
    t = 0.0
    while t < tmax and not done.all():
        u = 1.5*Umean*(1-(2*x/w-1)**2)          # slit profile, same mean speed
        u = np.maximum(u, 0.05*Umean)            # particles never stall fully at wall
        vx = vmax*np.sin(2*k*(x-x0)) * -1        # Phi>0 -> move to pressure node at x0
        x = np.where(done, x, np.clip(x+vx*dt, a, w-a))
        z = np.where(done, z, z+u*dt)
        done |= z >= L
        t += dt
    frac = np.mean(np.abs(x-x0) <= band)
    return dict(phi=Phi, vmax_mm_s=vmax*1e3, frac_in_band=frac, Umean_m_s=Umean)

rows = []
for name,(d,rho,beta) in spheres.items():
    for E in [10, 50, 100, 200]:
        for Q in [1, 2, 5, 10, 20]:
            for L in [5e-3, 10e-3]:
                r = simulate(d, rho, beta, E, Q, L)
                rows.append(dict(sphere=name, E_J_m3=E, p_amp_MPa=round(pa(E)/1e6,3),
                    Q_ml_min=Q, L_mm=L*1e3, phi=round(r['phi'],3), drift_mm_s=round(r['vmax_mm_s'],2),
                    mean_speed_m_s=round(r['Umean_m_s'],3), pct_within_25um=round(100*r['frac_in_band'],1)))
with open(f"{out}/focusing_grid.csv","w",newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=rows[0].keys()); wr.writeheader(); wr.writerows(rows)

# steering: node moved off-centre by phase shift (two opposed elements), TheraSphere, E=100, Q=5, L=10mm
steer = []
for off in [0, 0.05e-3, 0.10e-3, 0.15e-3, 0.20e-3]:
    r = simulate(25e-6, 3200, 1/40e9, 100, 5, 10e-3, x0=w/2+off)
    steer.append(dict(offset_mm=off*1e3, pct_within_25um=round(100*r['frac_in_band'],1)))

# sedimentation of glass spheres in the lumen
a=12.5e-6; vsed = 2/9*(3200-rho_f)*9.81*a**2/eta
summary = dict(lumen_mm=round(w*1e3,3), f_MHz=round(f/1e6,3), k=k,
   phi={n: round(phi(r_,b_),3) for n,(d_,r_,b_) in spheres.items()},
   drift_ratio_vs_Luo_same_field={n: round((phi(r_,b_)*(d_/2)**2)/(phi(1180,1/5.8e9)*(50e-6)**2),3) for n,(d_,r_,b_) in spheres.items()},
   force_ratio_vs_Luo_same_field={n: round((phi(r_,b_)*(d_/2)**3)/(phi(1180,1/5.8e9)*(50e-6)**3),4) for n,(d_,r_,b_) in spheres.items()},
   glass_settling_mm_s=round(vsed*1e3,2), steering_TheraSphere_E100_Q5_L10=steer)
json.dump(summary, open(f"{out}/summary.json","w"), indent=1)
print(json.dumps(summary, indent=1))
