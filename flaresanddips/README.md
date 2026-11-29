# M104 Light Curves

This project looks for changes in Chandra X-ray sources near M104, also called
the Sombrero Galaxy. It also looks up selected sources in Gaia and SIMBAD and
searches for their available TESS light curves.

## Set up

Install Python 3, then install the packages used by the scripts:

```powershell
python -m pip install numpy matplotlib scipy astropy astroquery lightkurve
```

The Chandra script reads files named `*_lc_ascii.txt` from `ascii_m104`.

## Run the Chandra analysis

From the project folder, run:

```powershell
python lightcurves.py
```

The current setting groups the data into 5 ks bins and searches groups of
1, 2, 5, and 10 bins using Poisson statistics. These windows cover 5, 10, 25,
and 50 ks. The main labels use simulated window probabilities below 0.05.
Plots and catalogue searches also include the broader candidates with a bin
at 2 sigma or more in either direction. It saves plots in `outputplots` and
writes the results to `outputplots/summary.csv`.

The summary includes `p_dip_simulated`, `p_flare_simulated`, and the original
`bin_event_type` for comparison. `peak_sigma`, `p_global`, `tier`, and the plot
markers still describe individual bins. Bin candidates use percentage folders
with their original sigma tiers. Accepted-window plots use percentage folders
ending in `window_detected`, so both sets can be inspected.

## Try the fake-data checks

The `faketest` folder has a script that makes sample light curves and another
that checks their results. To keep the sample data separate from the real
data, run these steps in a separate copy of the project.

In that copy, change the input line in `lightcurves.py` to:

```python
files = glob("faketest/ascii_test/*_lc_ascii.txt")
```

Then generate the samples, analyze them, and check the saved results:

```powershell
python faketest\fakedata.py
python lightcurves.py
python faketest\null.py
```

The generator makes 705 curves: 300 rectangular dip trials with different
depths and durations, 400 steady controls at two count rates, and five example
curves. The examples cover a steady source, a flare, an observing gap, an empty
source, and both a flare and a dip.

The checker reads `outputplots/summary.csv` and `outputplots/windows` directly.
It checks the example labels and reports steady-source false alarms and dip
recovery for the two window corrections. The plots and results stay in
`outputplots` in the separate project copy. The default input in the original
project remains `ascii_m104`.

## Window-search calibration

The window search now stores a second probability in each file under
`outputplots/windows/`. In addition to the original `p_windows` correction,
`lightcurves.py` writes a simulation-based `p_simulated` value for each search
window. The simulation estimate conditions on the observed total count and the
usable exposure in each bin, then compares each candidate against 4,999 steady
light curves that use the same total and exposure pattern.

`window_calibration.py` supplies functions imported by `lightcurves.py`; it
does not run a separate test when executed on its own. The main analysis calls
the simulations automatically. `faketest/null.py` evaluates their saved results.

## Look up sources

The main script automatically looks up real sources with a bin candidate or
a dip or flare window passing `window_limit`. Each source is queried once per
run, even if it appears in several observations. Fake-source names are skipped.

Gaia and SIMBAD candidates within 2 arcseconds are sorted by separation and
saved as ECSV tables in `outputplots/catalogues`. Nearby candidates need to be
reviewed before treating them as counterparts. An internet connection is needed.

## Look at TESS data

The same lookup function searches for SPOC TESS light curves within 5 arcseconds
of each selected source. If one target is returned, it downloads the first
available light curve and saves its plot in `outputplots/TESS`. Multiple target
candidates are left for review. This step also needs an internet connection.
