### I will be explaining my code intensively for a little introduction for those who may not be familiar with Python or this code

## Setting tools up

import os # lets us use our operating system
import csv  # reads and writes CSV files
from glob import glob # gets files / import one function
from multiprocessing import Pool # Dr. Di Stefano said this will code will be used to analyze more datasets in the future, so I am importing this to make analysis fast it basically gives a CPU core one file
# Not on Topic: pretty cool right? I am learning more about this and I rely on heavy documentation. People in ML use this.
import numpy as np # so that we can do math faster
import matplotlib # plotting
matplotlib.use("Agg")   # instead of creating windows, it gives us files
import matplotlib.pyplot as plt  # build fancier plots
from matplotlib.ticker import MultipleLocator, MaxNLocator, AutoMinorLocator  # control where the tick marks go
from scipy.stats import poisson, norm  # the statistics
from flaresanddips.window_calibration import estimate_rate, simulated_probabilities # compare with fake steady curves
import astropy.units as u
from astropy.coordinates import SkyCoord
from astroquery.simbad import Simbad
from time import sleep

##  Getting Files and condition


folder = os.path.dirname(os.path.abspath(__file__))
data_folder = os.path.join(folder, "flaresanddips")
os.chdir(data_folder) # moves to the folder with the light curves and output plots
bin_ks = 5  # bin width in ks
window_sizes = (1, 2, 5, 10) # numbers of bins; multiply by bin_ks for the duration
window_simulations = 4999 # how many fake steady curves to compare with each source
window_limit = 0.05 # a window passes if its simulated probability is below this
USE_Multiprocessing = True

files = glob("ascii_m104/*_lc_ascii.txt")# finds every file that ends with "_lc_ascii.txt"

## Look-Up: look at each light curve
def check_catalogues(source, obsid): # we are defining a function here
    # only load these tools when we actually do the catalogue lookups
    from astroquery.gaia import Gaia
    import lightkurve as lk
    # split the source name into RA and Dec
    s = source[1:]# drop the J
    i = max(s.find("+"), s.find("-"))# find the Dec sign
    ra, dec = s[:i], s[i:]

    # rewrite as hours/minutes/seconds and degrees/arcmin/arcsec
    coord = SkyCoord(f"{ra[0:2]}h{ra[2:4]}m{ra[4:]}s {dec[0:3]}d{dec[3:5]}m{dec[5:]}s", frame="icrs")

    os.makedirs("outputplots/catalogues", exist_ok=True)
    Gaia.ROW_LIMIT = -1  # return all candidates

    # the information we want from Gaia
    columns = ["source_id", "ra", "dec", "phot_g_mean_mag", "parallax", "parallax_error", "parallax_over_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "ruwe"]

    for catalogue in ("gaia", "simbad"):
        try:
            if catalogue == "gaia":
                # ask Gaia for objects within 2 arcseconds
                job = Gaia.cone_search_async(coord, radius=2 * u.arcsec, table_name="gaiadr3.gaia_source", columns=columns)
                result = job.get_results()
            else:
                # ask SIMBAD for objects within 2 arcseconds
                sleep(1) # space out requests
                result = Simbad.query_region(coord, radius=2 * u.arcsec)

            if result is None:  
                print(f"{source}: {catalogue}: no candidates")
                continue

            if len(result) > 0:
                # calculate how far each candidate is from our source
                # Gaia and current SIMBAD results use lowercase ra/dec in degrees
                candidates = SkyCoord(ra=result["ra"], dec=result["dec"], unit="deg", frame="icrs")
                result["separation_arcsec"] = coord.separation(candidates).arcsec
                result.sort("separation_arcsec")   # closest comes first

            # save the table, including its units
            result.write(f"outputplots/catalogues/{source}_{catalogue}.ecsv", format="ascii.ecsv", overwrite=True)

            print(f"{source}: {catalogue}: {len(result)} candidates")

        except Exception as error:
            # report the problem and continue with the other catalogue
            print(f"{source}: {catalogue} lookup failed: {error}")
    # look for TESS light curves for this source
    try:
        results = lk.search_lightcurve(coord, radius=5 * u.arcsec, mission="TESS", author="SPOC")
        print(results)

        if len(results) == 0:
            print(f"{source}: no SPOC light curves within 5 arcseconds.")
            return

        # several sectors for one target are fine; different targets need a closer look
        if len(set(results.target_name)) > 1:
            print(f"{source}: several possible TESS targets; review the results.")
            return

        tic = str(results.target_name[0])

        # download the first available light curve
        lc = results[0].download()
        if lc is None:
            print(f"{source}: download returned no data.")
            return

        lc = lc.remove_nans()
        if len(lc) == 0:
            print(f"{source}: no usable flux measurements.")
            return

        os.makedirs("outputplots/TESS", exist_ok=True)
        sector = lc.meta.get("SECTOR", "unknown")

        lc.plot(color="black", linewidth=0.8)
        plt.title(f"{source} - Chandra ObsID {obsid}\nTIC {tic} - TESS sector {sector}")
        plt.tight_layout()

        filename = f"outputplots/TESS/{source}_{obsid}_TIC{tic}_sector{sector}.png"
        # the process ID gives each worker its own temporary file name
        temporary = f"{filename}.{os.getpid()}.tmp"
        plt.savefig(temporary, format="png", dpi=200)
        # replace the old plot after the new image has finished saving
        os.replace(temporary, filename)
        plt.close()

    except Exception as error:
        print(f"{source}: TESS lookup failed: {error}")

## Window search: try groups of neighboring bins
def check_windows(lc, mu, good):
    # smaller probabilities mean a more unusual result
    dip_p = 1.0
    flare_p = 1.0

    dip_start = 0
    dip_end = 0
    flare_start = 0
    flare_end = 0
    tested = 0

    # size is a number of bins, not a duration in ks
    # slide each group along the curve, so neighboring groups can overlap
    for size in window_sizes:
        for start in range(len(lc) - size + 1):
            # start is included, but end is not: lc[start:end]
            end = start + size

            # don't join bins across an observing gap
            if not good[start:end].all():
                continue

            # compare the total observed and expected counts in this group
            counts = lc[start:end].sum()
            expected = mu[start:end].sum()

            if expected <= 0:
                continue

            tested += 1 # count only the groups we actually test

            # dip: this many counts or fewer; flare: this many counts or more
            p_dip = poisson.cdf(counts, expected)
            p_flare = poisson.sf(counts - 1, expected)

            # remember the strongest dip
            if tested == 1 or p_dip < dip_p:
                dip_p = p_dip
                dip_start = start
                dip_end = end

            # remember the strongest flare
            if tested == 1 or p_flare < flare_p:
                flare_p = p_flare
                flare_start = start
                flare_end = end

    if tested == 0:
        return []

    # rough correction for all the groups and both directions
    # the simulation comparison is calculated separately in analyze_one
    dip_global = min(1.0, 2 * tested * dip_p)
    flare_global = min(1.0, 2 * tested * flare_p)

    # save bin indices here; analyze_one converts the edges into ks for the CSV
    results = []
    results.append(("dip", dip_start, dip_end, dip_p, dip_global))
    results.append(("flare", flare_start, flare_end, flare_p, flare_global))

    return results
## Analyze: We rebin one light curve, score every bin, save a plot, and make a csv summary
def analyze_one(fname):  # we are defining a function here
# can name fname anything I want, I just named it fname for file name, clever amiright? ;)

    data = np.loadtxt(fname)  # numpy loads in for future analysis
    t0 = data[0, 1]  # start time
    dt = data[0, 3] - data[0, 1]  # end time minus start time
    nbin = round(bin_ks * 1000 / dt)   # how many raw bins make one larger bin

    t = [0] # bin edges
    lc = [] # counts total in a lightcurve
    ex = []  # exposure total

    # raw bins hold almost no photons
    for i in range(0, len(data), nbin):   # if i is 100 and nbin is 10, it will go 100, 110, 120, etc
        part = data[i:i + nbin]   # grabs the next nbin rows, this is one big bin
        cts = part[:, 4].sum()  # col 5
        expo = part[:, 7].sum()   # col 8
 
        #  telescope wasn't looking
        if expo == 0: 
            cts = np.nan  # NAN = not a number, this will be skipped

        lc.append(cts)  # save counts
        ex.append(expo) #save exposure
        t.append((part[-1, 3] - t0) / 1000)  # bin end time, we then put seconds to ks

    lc = np.array(lc, dtype=float)  # we can do math on the whole thing at once. This is a float so NaN is fine
    ex = np.array(ex, dtype=float)
    t = np.array(t)

    good = ex > 0   # True for bins where the telescope was looking
    # this checks exposure; the simulation helper also checks for invalid counts
    name = os.path.basename(fname).replace("_lc_ascii.txt", "") # file name without the folder or the ending
    total = np.nansum(lc)  # nansum skips the nan bins

    peak = 0.0  # biggest sign
    p_global = np.nan  
    event_type = "empty"
    bin_event_type = "empty"
    p_dip_simulated = 1.0
    p_flare_simulated = 1.0
    dip_window = None
    flare_window = None

    if total == 0:
        tier = "0_empty"  # nothing to analyze
    else:
        # this is why bins with less exposure don't look like fake dips
        rate = estimate_rate(lc, ex)
        # expected counts = baseline rate times usable exposure
        mu = np.where(good, rate * ex, np.nan)  
        windows = check_windows(lc, mu, good)
        # repeat the full search on fake steady curves, including the baseline fit
        simulated = simulated_probabilities(lc, ex, windows, sizes=window_sizes, simulations=window_simulations)
        folder = "outputplots/windows"
        os.makedirs(folder, exist_ok=True)

        filename = f"{folder}/{name}.csv"

        with open(filename, "w", newline="") as f:
            w = csv.writer(f)

            header = ["kind", "start_ks", "end_ks", "p_local", "p_windows"]
            header += ["p_simulated", "n_simulations", "bin_ks"]
            w.writerow(header)

            for window, p_simulated in zip(windows, simulated):
                kind, start, end, p, p_windows = window
                # t holds bin edges in ks, so t[end] is the right edge of the group
                start_time = t[start]
                end_time = t[end]

                row = [kind, start_time, end_time, p, p_windows]
                row += [p_simulated, window_simulations, bin_ks]
                w.writerow(row)

                # these accepted windows decide the main event_type label
                if kind == "dip":
                    p_dip_simulated = p_simulated
                    if p_simulated < window_limit:
                        dip_window = window
                else:
                    p_flare_simulated = p_simulated
                    if p_simulated < window_limit:
                        flare_window = window

        sig = np.full(len(lc), np.nan)  

        # use Poisson probabilities because many bins have only a few counts
        # sigma is a way to report that probability; the counts still use Poisson
        # clipping avoids infinite scores and keeps increases positive and dips negative
        

        for i in range(len(lc)):
            if not good[i]: # telescope wasn't looking, skip
                continue
            if lc[i] >= mu[i]: # flare side
                p = poisson.sf(lc[i] - 1, mu[i])
                sig[i] = norm.isf(np.clip(p,1e-300,0.5))
            else:  # dip side
                p = poisson.cdf(lc[i], mu[i])
                sig[i] = -norm.isf(np.clip(p, 1e-300, 0.5))
        # keep the old bin labels too, so I can compare the two searches
        
        has_flare = good & (sig >= 2)
        has_dip = good & (sig <= -2)

        # check the dip where I put it in the fake curve
        if name.startswith("dip_") and not name.startswith("dip_0pct_"):
            parts = name.split("_")
            duration = float(parts[-1].replace("ks", ""))

            found = False
            if dip_window is not None:
                # a flag elsewhere in the curve does not count as finding this fake dip
                start_time = t[dip_window[1]]
                end_time = t[dip_window[2]]
                found = start_time < 30 + duration and end_time > 30

            if found:
                print(name, "dip found")
            else:
                print(name, "dip missed")

        # the flare starts at a different time in these two tests
        if name in ("fl", "both"):
            if name == "fl":
                start = 45
                end = 50
            else:
                start = 60
                end = 65

            found = False
            if flare_window is not None:
                start_time = t[flare_window[1]]
                end_time = t[flare_window[2]]
                found = start_time < end and end_time > start

            if found:
                print(name, "flare found")
            else:
                print(name, "flare missed")

        # also check the dip in the curve with both events
        if name == "both":
            found = False
            if dip_window is not None:
                start_time = t[dip_window[1]]
                end_time = t[dip_window[2]]
                found = start_time < 35 and end_time > 30

            if found:
                print(name, "dip found")
            else:
                print(name, "dip missed")

        if has_flare.any() and has_dip.any():
            bin_event_type = "both"
        elif has_flare.any():
            bin_event_type = "flare"
        elif has_dip.any():
            bin_event_type = "dip"
        else:
            bin_event_type = "no_event"

        # use the windows for the main label
        if flare_window is not None and dip_window is not None:
            event_type = "both"
        elif flare_window is not None:
            event_type = "flare"
        elif dip_window is not None:
            event_type = "dip"
        else:
            event_type = "no_event"

        # most extreme bin
        peak = np.abs(sig[good]).max()
            

        # p_global is the rough single-bin correction, not the window probability
        # multiply by the usable bins and by 2 because we look for dips and flares
        # windows have their own p_windows and p_simulated values
        p_global = min(1.0, 2*good.sum()*norm.sf(peak))  # cap the probability at 1
        # these tiers describe the strongest individual bin
        if peak >= 5:
            tier = "1_special_5sigma"
        elif peak >= 4:
            tier = "2_notable_4sigma"
        elif peak >= 3:
            tier = "3_interesting_3sigma"
        elif peak >= 2:
            tier = "4_mild_2sigma"
        else:
            tier = "5_nothing_to_see_here"
    def percentage(percent):
        if percent < 25:
            return "0-25_percent"
        elif percent < 50:
            return "25-50_percent"
        elif percent < 75:
            return "50-75_percent"
        elif percent <= 100:
            return "75-100_percent"
        else:
            return "over_100_percent"
            
    ## Make the plot


    plt.figure(figsize=(6.5, 3))  # width height in inches
    plt.stairs(lc, t, baseline = None, color = "black", linewidth = 0.8)     # step plot: one flat step per bin. I chose black because it looks good but you choose any color you want
# None is there because the script will be later expecting a rela value. For now, it will be empty
    if total > 0:
        # the dashed line is what we'd see in each bin if the source never changed brightness
        plt.stairs(mu, t, baseline = None, color = "0.4", linestyle = "--", linewidth = 0.8, label = "constant-rate expectation")   # 0.4 is a dark gray

        centers = (t[:-1] + t[1:]) / 2  # middle of each bin, where markers go
        a = np.abs(sig)  # sig


        # creates icons           open o = 2-3 sigma, filled o = 3-4, diamond = 4-5, star = 5+
        red = "#b2182b"
        # nothing_to_see_here = a < 2 there is nothing unusual
        for i in range(len(centers)):
            if a[i] >= 5:
                plt.plot(centers[i], lc[i], "*", color=red, ms=11)
            elif a[i] >= 4:
                plt.plot(centers[i], lc[i], "D", color=red, ms=6)
            elif a[i] >= 3:
                plt.plot(centers[i], lc[i], "o", color=red, ms=6)
            elif a[i] >= 2:
                plt.plot(centers[i], lc[i], "o", mfc="none", mec=red, ms=6) # hollow

        # write the numbers next to the biggest bin
        j = np.nanargmax(a) # sig maximum Nan is removed
        if a[j] >= 2:
            # put the label on the left if the peak is near the right edge
            if centers[j] > 0.8 * t[-1]:
                offset = -8
                align = "right"
            else:
                offset = 8
                align = "left"

            label = rf"{lc[j]:.0f} counts, ${sig[j]:+.2f}\sigma$"
            plt.annotate(label, (centers[j], lc[j]),
                         textcoords="offset points", xytext=(offset, -3),
                         fontsize=8, ha=align)  # offset is in points
        plt.ylim(0, np.nanmax(lc) * 1.2)   # a bit of room on top so the dots don't get cut off

    # axes, lim, tick
    plt.xlabel("Time ~ ks")
    plt.ylabel(f"Counts per {bin_ks} ks bin")
    plt.xlim(0, t[-1])  # start at 0, end at the last bin
    plt.text(0.02, 0.95, name, transform=plt.gca().transAxes, va="top", fontsize=8)

    ax = plt.gca()  # gets the current axes so we can change the ticks
    ax.xaxis.set_major_locator(MultipleLocator(10))      # big tick mark every 10 ks                     
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))  # tick mark every 5 ks
    ax.yaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))    # 6 whole number y ticks
    ax.tick_params(which="both", direction="in", top=True, right=True)  

    # if it is empty
    if total == 0:
        plt.ylim(-0.1, 1)
        plt.yticks([0, 1])
        plt.text(t[-1] / 2, 0.5, "No Counts", ha="center")   # so you know it's empty 
    plt.tight_layout()  # stops the labels from getting cut off
    folders = set() # don't save the same curve twice in the same folder
    if total > 0:
        # save the bin candidates too, so I can inspect the lower scores
        for i in range(len(lc)):
            if not good[i] or not np.isfinite(mu[i]) or mu[i] <= 0:
                continue

            if sig[i] <= -2:
                # a 25% dip has 75% of the expected counts left
                percent_change = 100 * (1 - lc[i] / mu[i])
                kind = "dip"
            elif sig[i] >= 2:
                # a 100% flare has twice the expected counts
                percent_change = 100 * (lc[i] / mu[i] - 1)
                kind = "flare"
            else:
                continue

            band = percentage(percent_change)
            score = abs(sig[i])

            if score >= 5:
                bin_tier = "1_special_5sigma"
            elif score >= 4:
                bin_tier = "2_notable_4sigma"
            elif score >= 3:
                bin_tier = "3_interesting_3sigma"
            else:
                bin_tier = "4_mild_2sigma"

            folders.add(f"outputplots/{kind}/{band}/{bin_tier}")

        # keep the accepted windows marked separately
        # the sigma-tier folders above are the broader bin candidates for inspection
        for window, p_simulated in zip(windows, simulated):
            if p_simulated >= window_limit:
                continue

            kind, start, end, p, p_windows = window
            # measure the change across the whole window, not just its lowest or highest bin
            counts = lc[start:end].sum()
            expected = mu[start:end].sum()

            if kind == "dip":
                percent_change = 100 * (1 - counts / expected)
            else:
                percent_change = 100 * (counts / expected - 1)

            band = percentage(percent_change)
            folders.add(f"outputplots/{kind}/{band}/window_detected")
    if not folders:
        # empty curves and curves with no candidates still get a plot
        folders.add(f"outputplots/{event_type}/{tier}")
    for folder_path in sorted(folders):
        os.makedirs(folder_path,exist_ok=True)
        # save a new file first, then replace the old PNG
        filename = f"{folder_path}/{name}.png"
        # each worker uses its process ID so temporary names don't clash
        temporary = f"{filename}.{os.getpid()}.tmp"
        plt.savefig(temporary, format="png", dpi=200)
        os.replace(temporary, filename)
    plt.close()

    # keep both the window label and the old bin label in the summary
    return (name, int(total), int(good.sum()), peak, p_global, event_type, tier,
            p_dip_simulated, p_flare_simulated, bin_event_type)

def catalogue_jobs(summary):
    checked = set()
    jobs = []

    for name, total, n_bins, peak, pg, event_type, tier, pdip, pflare, bin_type in summary:
        # look up candidates from either search, even if only one search flagged them
        bin_candidate = bin_type in ("flare", "dip", "both")
        window_candidate = event_type in ("flare", "dip", "both")
        if not bin_candidate and not window_candidate:
            continue

        # fake sources do not have real sky coordinates
        if not name.startswith("J") or "_" not in name:
            continue

        source, obsid = name.rsplit("_", 1)

        # one sky position can appear in several Chandra observations
        if source in checked:
            continue

        checked.add(source)
        jobs.append((source, obsid))
    return jobs

# Run Summary Run Analysis


if __name__ == "__main__": # do this  so that we prevent infinite spawning (Windows or macOS)
    os.makedirs("outputplots", exist_ok=True)

    # run analyze_one on every file
    if USE_Multiprocessing:
        with Pool() as pool: # one worker per CPU core
            summary = pool.map(analyze_one, files) # different files per worker
    else:
        summary = [analyze_one(f) for f in files] # same

    summary.sort(key=lambda r: -r[3])   # r[3] is biggest sig, biggest is put first by -

    # you can open this csv file in excel
    with open("outputplots/summary.csv", "w", newline="") as f: # newline="" does not put blank rows
        w = csv.writer(f)
        header = ["source_obsid", "total_counts", "n_bins", "peak_sigma", "p_global", "event_type", "tier"]
        header += ["p_dip_simulated", "p_flare_simulated", "bin_event_type"]
        w.writerow(header)

        for r in summary:
            row = [r[0], r[1], r[2], f"{r[3]:.2f}", f"{r[4]:.3g}", r[5], r[6]]
            row += [f"{r[7]:.6g}", f"{r[8]:.6g}", r[9]]
            w.writerow(row)

    # Do the same thing but terminal
    print(f"{'source':45s} {'counts':>7s} {'peak':>6s} {'p_bins':>9s} {'dip_p':>8s} {'flare_p':>8s}  {'window_type':14s} bin_tier")

    for name, total, n_bins, peak, pg, etype, tier, pdip, pflare, bin_type in summary:
        print(f"{name:45s} {total:7d} {peak:6.2f} {pg:9.3g} {pdip:8.3g} {pflare:8.3g}  {etype:14s} {tier}")
    jobs = catalogue_jobs(summary)

    if USE_Multiprocessing and jobs:
        # use fewer workers for online requests than for the local analysis
        with Pool(processes=2) as pool:  # look up two sources at a time
            # give each worker one source at a time
            pool.starmap(check_catalogues, jobs, chunksize=1)
    else:
        for source, obsid in jobs:
            check_catalogues(source, obsid)
# plots generated
    print(f"\nSaved {len(files)} plots")

## coder's, author's, my note??
# I hope you were able to understand my code pretty well. I know it is long
#but if people would look at this in the future when my portion of this project is finished, I want them to understand this. 
#If any questions, contact me at danieldizon.mjd@gmail.com 
# I'll get to you soon ;)

# MJD
### end