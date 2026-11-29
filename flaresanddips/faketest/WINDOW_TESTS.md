# Window-search tests

In a separate project copy, set the input glob in `lightcurves.py` to
`faketest/ascii_test/*_lc_ascii.txt`. Run `python faketest\fakedata.py`, then
`python lightcurves.py`, then `python faketest\null.py` using that copy's Python
environment. The generator
now includes 200 steady sources at 4 counts per ks, matching the dip tests,
alongside the existing controls at 2 counts per ks.

Each CSV in `outputplots/windows` has two search-wide probability columns:

- `p_windows`: the earlier correction, multiplying the local probability by the
  number of windows and both directions.
- `p_simulated`: the probability estimated from 4,999 simulated steady curves.

The simulations keep the observed total count and the usable exposure in each
bin. Photons are distributed in proportion to exposure. Each simulation repeats
the five baseline passes and searches all the configured window sizes for both
dips and flares. Its strongest result is compared with the observed candidate.
The calculation includes ties and uses `(as_extreme + 1) / (simulations + 1)`,
so the smallest reported probability is 0.0002, rather than zero.

This tests a constant-rate Poisson source, conditional on its observed total.
The input must contain integer photon counts and valid exposure. The correction
covers the search within one light curve. Searching more sources or additional
search settings requires further consideration.

`faketest/null.py` compares both corrections at a threshold of 0.05. It reports
false alarms separately at the two count rates. For dip recovery, the strongest
saved dip window must overlap the injected interval. The test generator currently
uses rectangular dips; other shapes need additional tests.

Set `window_limit = 0.01` in `faketest/null.py` to compare a stricter simulation
threshold with the old 0.05 correction. You can do this using the saved
probabilities; there is no need to repeat the simulations. Lower thresholds
usually reduce both false alarms and recovery. Calibration is not a promise of
more detections at the same actual false-alarm rate.

The main `event_type` label uses
`p_simulated < window_limit`, with `window_limit = 0.05` in `lightcurves.py`.
A curve is labelled `both` only when both the dip and flare windows pass.
The summary includes `p_dip_simulated` and `p_flare_simulated` so these decisions
can be checked directly. `bin_event_type`, `peak_sigma`, `p_global`, and `tier`
retain the individual-bin results; the plot markers also show individual bins.

Catalogue searches include both the broader bin candidates and accepted window
detections. A source is looked up once per run. The catalogue queue therefore
does not require the main window label to pass when a bin candidate is present.

The original bin-candidate plots are also saved under
`outputplots/<dip or flare>/<percentage band>/<sigma tier>/`.

Accepted-window plots are saved under
`outputplots/<dip or flare>/<percentage band>/window_detected/`. The percentage
uses the total observed and expected counts in that window. It is separate from
the individual-bin sigma tiers. Old plot files are not removed automatically.

The current 5 ks base bins make the configured windows 5, 10, 25, and 50 ks long.
The generator still injects 1, 5, and 10 ks dips; short injections can be diluted
within the larger base bins. Set the input glob in `lightcurves.py` to
`faketest/ascii_test/*_lc_ascii.txt` when testing, and keep fake-test outputs in a
separate project copy. The default glob reads real data from `ascii_m104`.
