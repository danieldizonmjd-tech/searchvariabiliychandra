## main pipeline script for M104 globular cluster light curves
# imports again

import os
import sys
import csv
import json
import importlib
import subprocess
import tempfile
from datetime import datetime

## Settings
project = os.path.dirname(os.path.abspath(__file__))
output_folder = os.path.join(project, "runs")
# catalogue.py sets the target lists and search radii
target_names = ["M104 GC 004"]  # leave empty for all targets. used this example
raw_bin_seconds = 10  # raw bins; lightcurves.py sets the analysis bin size
energy_min = 500  # eV, for ACIS
energy_max = 7000
look_up_catalogues = False  # today is November 26, 2026. As of now, Gaia is down so I will be skipping the catalogue lookups. Set to True if you want to check for counterparts in the catalogues.

ciao_data_folder = "/home/ddizo/chandra_work"
wsl_distribution = "Ubuntu"
conda_path = "/home/ddizo/miniforge3/bin/conda"
ciao_environment = "ciao-4.17"

chandrapy_version = "f176ffbef9c49da220797b5b3026097ae8c7ff3c"
chandrapy_url = f"https://github.com/aditya-k1000/ChandraPy/archive/{chandrapy_version}.zip"


def save_csv(filename, rows, columns):
    with open(filename, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=columns)
        w.writeheader()
        w.writerows(rows)


## Find sources and observations
def search_catalogues(run_folder):
    """Run each catalogue search and collect the source tables."""
    sys.path.insert(0, project)
    import catalogue

    sources = []
    errors = []
    previous_folder = os.getcwd()
    os.chdir(catalogue.folder)
    try:
        for input_file in catalogue.input_files:
            name = os.path.splitext(os.path.basename(input_file))[0]
            folder = os.path.join(run_folder, "catalogues", name)
            errors.extend(catalogue.run_search(input_file, folder, target_names))
            filename = os.path.join(folder, "sources.csv")
            if os.path.isfile(filename):
                with open(filename, newline="", encoding="utf-8-sig") as f:
                    sources.extend(csv.DictReader(f))
    finally:
        os.chdir(previous_folder)
    return sources, errors


## Extract each source once per observation
def make_jobs(sources):
    import astropy.units as u
    from astropy.coordinates import SkyCoord

    jobs = {}
    for row in sources:
        obsid = int(row["obsid"])
        key = (row["source_id"], obsid)
        if key not in jobs:
            coord = SkyCoord(float(row["source_ra_deg"]), float(row["source_dec_deg"]), unit="deg")
            ra = coord.ra.to_string(unit=u.hourangle, sep="", precision=6, pad=True)
            dec = coord.dec.to_string(unit=u.deg, sep="", precision=5, pad=True, alwayssign=True)
            jobs[key] = {"source_id": row["source_id"], "source": "J" + ra + dec,"obsid": obsid, "ra_deg": coord.ra.deg, "dec_deg": coord.dec.deg,"targets": []}
        if row["target"] not in jobs[key]["targets"]:
            jobs[key]["targets"].append(row["target"])

    jobs = list(jobs.values())
    jobs.sort(key=lambda r: (r["obsid"], r["source_id"]))
    return jobs


## These functions run in CIAO on WSL
def prepare_chandrapy(folder):
    import fcntl

    os.makedirs(folder, exist_ok=True)
    lock_file = os.path.join(os.path.dirname(folder), "packages.lock")
    with open(lock_file, "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        marker = os.path.join(folder, "installed_version.txt")
        saved_version = ""
        if os.path.isfile(marker):
            with open(marker) as f:
                saved_version = f.read().strip()
        if saved_version != chandrapy_version:
            print("Installing ChandraPy in", folder, flush=True)
            # Keep these packages separate from the existing CIAO installation.
            install_environment = os.environ.copy()
            install_environment.pop("LD_LIBRARY_PATH", None)
            command = [sys.executable, "-m", "pip", "install", "--target", str(folder)]
            command += ["--upgrade", "--no-deps", "--no-compile"]
            command += ["pandas==2.3.3", "pytz==2025.2", chandrapy_url]
            subprocess.run(command, check=True, env=install_environment)
            with open(marker, "w") as f:
                f.write(chandrapy_version + "\n")
    sys.path.insert(0, str(folder))
    importlib.invalidate_caches()


def prepare_observation(obsid, data_folder):
    import fcntl
    from astropy.io import fits
    from ChandraPy.Download import download_and_reprocess_obsid # pyright: ignore[reportMissingImports]
# there will be error if not pyright: ignore[reportMissingImports]
    folder = os.path.join(data_folder, str(obsid))
    os.makedirs(data_folder, exist_ok=True)
    lock_file = os.path.join(data_folder, f"{obsid}.lock")
    with open(lock_file, "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        event_file = os.path.join(folder, f"{obsid}_evt2.fits")
        ready_file = os.path.join(folder, "ready.json")
        if os.path.exists(ready_file) and os.path.exists(event_file):
            print("Using saved ObsID", obsid, flush=True)
            return folder
        if os.path.exists(folder):
            raise RuntimeError("Incomplete pipeline download: " + str(folder))

        # Finish the download here before saving it for later runs.
        previous_folder = os.getcwd()
        with tempfile.TemporaryDirectory(prefix="download_", dir=data_folder) as temporary:
            try:
                download_and_reprocess_obsid(temporary, obsid)
            finally:
                os.chdir(previous_folder)
            downloaded = os.path.join(temporary, str(obsid))
            with fits.open(os.path.join(downloaded, f"{obsid}_evt2.fits")) as hdus:
                instrument = hdus[0].header["INSTRUME"]
            dtf_file = os.path.join(downloaded, f"{obsid}_dtf1.fits")
            if instrument == "HRC" and not os.path.exists(dtf_file):
                raise FileNotFoundError("HRC dead-time file was not downloaded.")
            details = {"obsid": obsid, "chandrapy_version": chandrapy_version,
                       "instrument": instrument}
            with open(os.path.join(downloaded, "ready.json"), "w") as f:
                json.dump(details, f, indent=2)
            os.rename(downloaded, folder)
    return folder


## Put the extracted counts into the format lightcurves.py reads
def write_ascii(lightcurve_file, filename):
    import numpy as np
    from astropy.io import fits

    with fits.open(lightcurve_file) as hdus:
        table = hdus[1].data
        start = np.array(table["TIME_MIN"], dtype=float)
        end = np.array(table["TIME_MAX"], dtype=float)
        counts = np.array(table["COUNTS"], dtype=float)
        exposure = np.array(table["EXPOSURE"], dtype=float)

    if len(start) < 2:
        raise ValueError("The original analyser needs at least two raw bins.")
    if not np.isfinite([start, end, counts, exposure]).all():
        raise ValueError("The extracted light curve contains non-finite values.")
    dt = end[0] - start[0]
    if dt <= 0 or not np.allclose(end - start, dt, rtol=1e-6, atol=1e-5):
        raise ValueError("The raw bins must have a constant positive width.")
    if (counts < 0).any() or (exposure < 0).any() or not np.allclose(counts, np.rint(counts)):
        raise ValueError("Use raw non-negative counts and usable exposure.")
    if ((exposure == 0) & (counts != 0)).any():
        raise ValueError("Counts were found in a bin with no exposure.")

    index = np.rint((start - start[0]) / dt).astype(int)
    if (np.diff(index) <= 0).any():
        raise ValueError("The extracted times do not lie on a regular grid.")

    # Use the full span so rounding in one bin's width does not build up.
    spacing = (start[-1] - start[0]) / index[-1]
    if not np.isclose(spacing, dt, rtol=1e-6, atol=1e-5) or not np.allclose(start, start[0] + index * spacing, rtol=0, atol=1e-4):
        raise ValueError("The extracted times do not lie on a regular grid.")
    dt = spacing

    # Keep gaps as zero-exposure rows so rebinning does not join across them.
    data = np.zeros((int(index[-1]) + 1, 8))
    data[:, 1] = start[0] + np.arange(len(data)) * dt
    data[:, 3] = data[:, 1] + dt
    data[index, 1] = start
    data[index, 3] = end
    data[index, 4] = counts
    data[index, 7] = exposure
    np.savetxt(filename, data, fmt="%.17g")
    return int(counts.sum()), float(exposure.sum())


## Download the observations and extract their light curves
def extract_source(source, obsid, data_folder, run_folder, binsize, energy_min, energy_max):
    """Make a source region, extract its light curve and save the ASCII table."""
    from ChandraPy import Lightcurves, Utilities # pyright: ignore[reportMissingImports]

    folder = os.path.join(run_folder, "extractions", f"{source}_{obsid}")
    os.makedirs(folder)
    os.chdir(data_folder)
    Utilities.save_source_region(folder, data_folder, source)

    event_file = os.path.join(data_folder, f"{obsid}_evt2.fits")
    instrument = Utilities.instrument_checker(event_file)
    if instrument == "ACIS":
        Lightcurves.acis_lightcurve_generator( folder, data_folder, source, binsize, energy_min, energy_max,remove_intermediate=False)
    elif instrument == "HRC":
        Lightcurves.hrc_lightcurve_generator(folder, data_folder, source, binsize, remove_intermediate=False)
    else:
        raise ValueError("Unsupported instrument: " + instrument)

    lightcurve_file = os.path.join(folder, f"{source}.lc")
    filename = os.path.join(run_folder, "ascii", f"{source}_{obsid}_lc_ascii.txt")
    counts, exposure = write_ascii(lightcurve_file, filename)
    return filename, counts, exposure


def extract_lightcurves(manifest_file):
    with open(manifest_file, encoding="utf-8") as f:
        config = json.load(f)
    run_folder = config["run_folder"]
    os.environ["MPLBACKEND"] = "Agg"
    # Avoid the CIAO library conflict with Ubuntu's system commands.
    os.environ.pop("LD_LIBRARY_PATH", None)
    prepare_chandrapy(config["packages_folder"])

    from ciao_contrib.runtool import new_pfiles_environment # pyright: ignore[reportMissingImports]
    jobs_by_obsid = {}
    for job in config["jobs"]:
        obsid = job["obsid"]
        if obsid not in jobs_by_obsid:
            jobs_by_obsid[obsid] = []
        jobs_by_obsid[obsid].append(job)

    ascii_folder = os.path.join(run_folder, "ascii")
    os.makedirs(ascii_folder)
    columns = ["source_id", "source", "obsid", "status", "total_counts", "exposure_s", "ascii_file", "error"]
    failed = 0

    status_file = os.path.join(run_folder, "extraction_status.csv")
    with open(status_file, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=columns)
        w.writeheader()
        # Give this run its own CIAO parameter files.
        with new_pfiles_environment():
            for obsid, jobs in jobs_by_obsid.items():
                download_error = ""
                try:
                    data_folder = prepare_observation(obsid, config["data_folder"])
                except Exception as error:
                    download_error = str(error)

                for job in jobs:
                    source = job["source"]
                    row = {"source_id": job["source_id"], "source": source,
                           "obsid": obsid, "status": "failed"}
                    try:
                        if download_error:
                            raise RuntimeError(download_error)
                        print("\nExtracting", source, "ObsID", obsid, flush=True)
                        filename, counts, exposure = extract_source(
                            source, obsid, data_folder, run_folder, config["raw_bin_seconds"],
                            config["energy_min"], config["energy_max"]
                        )
                        row.update(status="ok", total_counts=counts, exposure_s=exposure,
                                   ascii_file=os.path.basename(filename))
                    except Exception as error:
                        failed += 1
                        row["error"] = str(error)
                        print(source, obsid, "failed:", error, flush=True)
                    finally:
                        os.chdir(run_folder)
                    w.writerow(row)
                    f.flush()
    return failed


## Run the existing dip and flare code
def analyse_lightcurves(run_folder):
    sys.path.insert(0, project)
    sys.path.insert(0, os.path.join(project, "flaresanddips"))
    import lightcurves

    # Keep this run's plots separate from the older results.
    os.chdir(run_folder)
    os.makedirs("outputplots", exist_ok=True)
    summary = []
    errors = []
    with open(os.path.join(run_folder, "extraction_status.csv"), newline="", encoding="utf-8-sig") as f:
        extracted = list(csv.DictReader(f))
    for row in extracted:
        if row["status"] != "ok":
            continue
        filename = os.path.join(run_folder, "ascii", row["ascii_file"])
        try:
            print("Analysing", row["ascii_file"], flush=True)
            result = lightcurves.analyze_one(filename)
            summary.append(result)
        except Exception as error:
            errors.append({"file": row["ascii_file"], "error": str(error)})
            print(row["ascii_file"], "analysis failed:", error, flush=True)

    summary.sort(key=lambda r: -r[3])
    with open("outputplots/summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        header = ["source_obsid", "total_counts", "n_bins", "peak_sigma", "p_global", "event_type", "tier"]
        header += ["p_dip_simulated", "p_flare_simulated", "bin_event_type"]
        w.writerow(header)
        for row in summary:
            w.writerow(row)
    save_csv(os.path.join(run_folder, "analysis_errors.csv"), errors, ["file", "error"])

    if look_up_catalogues:
        for source, obsid in lightcurves.catalogue_jobs(summary):
            lightcurves.check_catalogues(source, obsid)
    print("Saved", len(summary), "analysed light curves in", os.path.join(run_folder, "outputplots"), flush=True)
    return len(errors)


## Windows starts the CIAO part through WSL
def wsl_path(path):
    path = os.fspath(path).replace("\\", "/")
    command = ["wsl.exe", "-d", wsl_distribution, "--exec", "wslpath", "-a", "-u", path]
    result = subprocess.run(command, check=True, capture_output=True, text=True)
    return result.stdout.strip()


def run_pipeline():
    if os.name != "nt":
        raise SystemExit("Run this main script with the Windows project Python. It calls CIAO in WSL.")
    ciao = ["wsl.exe", "-d", wsl_distribution, "--exec", conda_path, "run",
            "--no-capture-output", "-n", ciao_environment, "python"]
    subprocess.run(ciao + ["-c", "import ciao_contrib.runtool"], check=True)

    date = datetime.now().strftime("%Y%m%d-%H%M%S-%f")
    run_folder = os.path.join(output_folder, date)
    os.makedirs(run_folder)
    print("Results:", run_folder, flush=True)
    sources, errors = search_catalogues(run_folder)
    jobs = make_jobs(sources)
    if not jobs:
        raise SystemExit("No source/ObsID pairs to extract. Check the new catalogue CSVs and errors.csv.")

    config = {"run_folder": wsl_path(run_folder),"data_folder": ciao_data_folder,"packages_folder": wsl_path(os.path.join(output_folder, "packages")),"raw_bin_seconds": raw_bin_seconds, "energy_min": energy_min,"energy_max": energy_max, "jobs": jobs}
    manifest = os.path.join(run_folder, "jobs.json")
    with open(manifest, "w", encoding="utf-8") as f:
        json.dump(config, f, indent=2)
    print("\nExtracting", len(jobs), "source/ObsID pairs", flush=True)
    script = os.path.abspath(__file__)
    result = subprocess.run(ciao + [wsl_path(script), "--extract", wsl_path(manifest)])
    if not os.path.exists(os.path.join(run_folder, "extraction_status.csv")):
        raise SystemExit("Extraction could not start. See the CIAO output above. Results: " + str(run_folder))
    failed_analysis = analyse_lightcurves(run_folder)
    if errors or result.returncode or failed_analysis:
        raise SystemExit("Some steps failed. Check errors.csv, extraction_status.csv and analysis_errors.csv in " + str(run_folder))
    print("\nPipeline finished:", run_folder, flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--extract":
        failed = extract_lightcurves(sys.argv[2])
        if failed:
            raise SystemExit(1)
    elif len(sys.argv) == 1:
        run_pipeline()
    else:
        raise SystemExit("Change the settings at the top, then run this script without extra options.")
## end