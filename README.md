# Acoustic centring microcatheter tip for Y-90 radioembolization

Code and results for an early computational feasibility study (1D model) of an acoustic centring microcatheter tip.

All files are in the `acoustic-centring-catheter-code` folder.

- `check.py`: particle-tracking model (Gor'kov radiation force, Stokes drag, parabolic flow) in a 0.021-inch lumen at 1.39 MHz. Run `python3 check.py <output_folder>`
- `fig.py`: draws the figure from `focusing_grid.csv`
- `focusing_grid.csv`: full sweep (microsphere type, energy density, injection rate, active length, % centred)
- `summary.json`: contrast factors, force ratios, steering and settling results
- `Figure_focusing_map.png`: the figure

Needs Python 3 with NumPy (and Matplotlib for the figure).

The later split-tip acoustic switch design is at https://github.com/adityaojha1201/acoustic-switch-microcatheter
