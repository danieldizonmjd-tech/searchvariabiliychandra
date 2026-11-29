# Chandra variability search

This project finds Chandra observations and possible X-ray counterparts, extracts light curves with ChandraPy, and searches for dips and flares.

## Run the pipeline

Run `main.py` from Windows. It starts the extraction step inside Ubuntu/WSL using the CIAO environment set near the top of the file. CIAO must already be installed in Ubuntu; see the [CIAO installation instructions](https://cxc.cfa.harvard.edu/ciao4.17/download/conda.html).

Set up the Windows packages:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe main.py
```

Check `conda_path`, `ciao_environment`, and `ciao_data_folder` in `main.py` for your computer. The current CIAO data folder is `/home/ddizo/chandra_work`. Keeping large working files inside Ubuntu avoids repeatedly accessing the Windows drive during reprocessing. ChandraPy and its additional dependencies are installed automatically in a separate folder.

The current example selects `M104 GC 004`. Set `target_names = []` to search all targets in the lists selected in `catalogue.py`; those lists currently contain the Harris Milky Way clusters and the Fahrion M104 clusters. The two nearby-galaxy lists are also included as optional inputs.

The archive search radius is 10 arcminutes. Individual cluster-to-CSC matches use 5 arcseconds. The cluster searches include ACIS-I, ACIS-S, HRC-I and HRC-S. A nearby catalogue source is a possible counterpart and still needs review.

Each run writes to `runs/<date>/`: catalogue CSVs, extracted ASCII light curves, extraction status, plots and a summary. Completed observations are cached and reused. `look_up_catalogues` currently defaults to `False`; set it to `True` to also query Gaia, SIMBAD and TESS.

## Analysis settings

`lightcurves.py` currently uses 5 ks bins and searches windows of 1, 2, 5 and 10 bins (5, 10, 25 and 50 ks). It compares the window search with 4,999 simulated steady curves and flags windows with `p_simulated < 0.05`. The simulations use the observed count total and exposure pattern. `p_global` describes the separate single-bin search.

Individual bins at 2 sigma or more are kept as broader inspection candidates. Detection labels are screening results; a label by itself does not confirm a physical flare or dip.

## Other scripts

- `catalogue.py`: run the archive and CSC searches without extraction. Catalogue helpers are in `catalogue_functions.py`.
- `lightcurves.py`: analyse existing ASCII files in `flaresanddips/ascii_m104/`. Standalone results go to `flaresanddips/outputplots/`.
- `cluster/plot_m104.py`: make the three M104 maps from the included saved map data and optical images.
- `flaresanddips/faketest/fakedata.py`: generate fake curves. In a separate project copy, change the input glob in `lightcurves.py` to `faketest/ascii_test/*_lc_ascii.txt`, run the analysis, then run `flaresanddips/faketest/null.py` to check false alarms and dip recovery. Keep `null.py`'s threshold consistent with `lightcurves.py`.

```powershell
.\.venv\Scripts\python.exe cluster\plot_m104.py
.\.venv\Scripts\python.exe -m unittest discover -s tests
```

The time-grid regression tests cover long CIAO timestamps, missing bins and invalid inputs. Conversion preserves the original times, counts and exposures; gaps remain zero-exposure rows.

## Data and maps

Target inputs come from the Harris Milky Way cluster catalogue, Fahrion et al. (2025, Table D.1), the McMaster catalogue of globular-cluster systems in galaxies, and the broader Karachentsev et al. (2013) nearby-galaxy list. The input CSVs include source references. M104 map backgrounds are from Legacy Surveys DR10 and the saved X-ray matches are from CSC 2.2.

Large Chandra observation downloads, local query caches and generated analysis runs are not included.

![M104 globular clusters and Chandra observations](cluster/m104-full-field.png)
