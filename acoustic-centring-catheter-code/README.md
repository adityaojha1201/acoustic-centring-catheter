# Acoustic centring microcatheter tip for Y-90 radioembolization

Code and results for the computational feasibility study.

- `check.py` - particle-tracking model (Gor'kov radiation force, Stokes drag, parabolic axial flow) in a 0.021-inch lumen at 1.39 MHz. Run: `python3 check.py <output_folder>`
- `fig.py` - draws Figure 1 from `focusing_grid.csv`. Run: `python3 fig.py <output_folder>`
- `focusing_grid.csv` - full sweep (microsphere type, energy density, injection rate, active length, % centred)
- `summary.json` - contrast factors, force ratios, off-axis steering and settling results
- `Figure_focusing_map.png` - Figure 1

Requires Python 3 with NumPy (and Matplotlib for the figure).
