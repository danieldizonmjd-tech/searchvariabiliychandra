# Chandra variability search

Find Chandra observations, extract light curves with ChandraPy, and search for dips and flares.

Requires Windows, Ubuntu/WSL and CIAO. Check the CIAO paths in `main.py`.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe main.py
```

- The default target is `M104 GC 004`. Set `target_names = []` in `main.py` to run all targets in the lists selected in `catalogue.py`.
- Set `look_up_catalogues = True` to enable Gaia, SIMBAD and TESS lookups.
- Change the bin size and simulation settings in `lightcurves.py`.
- Results go to `runs/<date>/`. Keep CIAO working data inside Ubuntu.

- `cluster/`: catalogue lists, search results and M104 maps.
- `flaresanddips/`: light curves, simulations, fake-data checks and plots.
- `runs/`: saved catalogue, extraction and analysis results.
