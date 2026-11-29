## Search Chandra observations and X-ray sources
# imports
import os
import sys
import math
from datetime import datetime

import requests
from catalogue_functions import (read_targets, find_observations, find_sources, find_webchaser,cross_check, compare_webchaser, save_results)

## settings
folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cluster")
input_files = ["results/harrismilkywaycluster/rawharrisdataset.csv","results/m104clusters/rawm104.csv"]
max_distance_mpc = 10
radius_arcmin = 10  # Chandra archive search radius
match_radius_arcsec = 5  # CSC matches for clusters
instruments = ["ACIS-I", "ACIS-S", "HRC-I"]
cluster_instruments = instruments + ["HRC-S"]
use_saved_queries = True


def run_search(input_file, output_folder=None, target_names=()):
    targets = read_targets(input_file, max_distance_mpc, radius_arcmin, match_radius_arcsec, radius_arcmin)

    if target_names:
        targets = [target for target in targets if target["target"] in target_names]
    if not targets:
        return []

    for target in targets:
        if target.get("kind") != "globular_cluster":
            target["radius_arcmin"] = radius_arcmin
    list_name = os.path.splitext(os.path.basename(input_file))[0]
    if output_folder is None:
        output_folder = "results/" + list_name + "_" + datetime.now().strftime("%Y%m%d-%H%M%S")
    os.makedirs(output_folder, exist_ok=True)
    os.makedirs("saved_queries", exist_ok=True)

    session = requests.Session()
    session.headers["User-Agent"] = "Daniel-catalogue-search/1.0"
    observations = []
    sources = []
    summary = []
    webchaser_checks = []
    errors = []

    for target in targets:
        name = target["target"]
        print("\nSearching", name, flush=True)

        # Find observations covering the field and the target's position.
        allowed = instruments
        if target.get("kind") == "globular_cluster":
            allowed = cluster_instruments
        archive, center, archive_ok, center_ok, failed = find_observations(session, target, allowed, use_saved_queries)
        errors.extend(failed)

        # Find CSC sources and the ObsIDs they belong to.
        csc, csc_ok, failed = find_sources(session, target, use_saved_queries)
        errors.extend(failed)
        rows, totals = cross_check(target, archive, csc, center, archive_ok, csc_ok, center_ok)

        # Look up those ObsIDs in the WebChaSeR-side observation catalogue.
        obsids = [row["obsid"] for row in rows]
        webchaser, webchaser_ok, failed = find_webchaser(session, target, obsids, use_saved_queries)
        errors.extend(failed)
        checks = compare_webchaser(target, rows, webchaser, webchaser_ok, csc_ok)

        status = "ok"
        if not obsids:
            status = "not_checked_no_obsids"
        elif not webchaser_ok:
            status = "failed"

        # leave this blank if either lookup failed
        matches = ""
        if webchaser_ok and csc_ok:
            matches = 0
            for check in checks:
                if check["crosscheck"] == "both":
                    matches += 1

        totals["webchaser_query_status"] = status
        totals["n_webchaser_csc_matches"] = matches

        observations.extend(rows)
        webchaser_checks.extend(checks)
        summary.append(totals)
        for source in csc:
            source["target"] = name
            sources.append(source)

        print(name, "observations:", totals["n_observations"],
              "CSC sources:", totals["n_csc_sources"],
              "WebChaSeR matches:", totals["n_webchaser_csc_matches"], flush=True)

    # Rank targets by total exposure and group their observations together.
    save_results(output_folder, summary, observations, sources, webchaser_checks, errors)
    session.close()
    print("\nSaved results:", os.path.abspath(output_folder))
    print("Light-curve availability has not been checked.")
    return errors


if __name__ == "__main__":
    if len(sys.argv) > 1:
        raise SystemExit("Change the settings at the top, then run this file without extra options.")
    os.chdir(folder)
    if not math.isfinite(max_distance_mpc) or max_distance_mpc <= 0:
        raise ValueError("max_distance_mpc must be positive.")

    errors = []
    for input_file in input_files:
        errors.extend(run_search(input_file))
    if errors:
        print("Some requests failed. Check errors.csv.")
        raise SystemExit(1)
## end