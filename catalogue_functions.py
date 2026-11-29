## Functions used by catalogue.py

# imports
import csv
import io
import math
import os
import xml.etree.ElementTree as ET

import requests
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse_single_table

## services
archive_url = "https://cda.cfa.harvard.edu/fps-dbdal-rest/jax-rs/main/footprints"
webchaser_url = "https://cda.cfa.harvard.edu/cxctap/sync"  # Chandra Observation Catalogue
csc_url = "https://cda.cfa.harvard.edu/csc22tap/sync"
max_rows = 100000

def read_targets(filename, max_distance=10, default_radius=3,
                 match_radius_arcsec=5, cluster_radius_arcmin=10):
    if not math.isfinite(match_radius_arcsec) or not 0 < match_radius_arcsec <= 3600:
        raise ValueError("Choose a positive CSC match radius no larger than 3600 arcsec.")
    with open(filename, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for column in ("target", "ra_deg", "dec_deg", "distance_mpc"):
            if column not in (reader.fieldnames or []):
                raise ValueError("The target CSV is missing " + column)
        rows = list(reader)

    targets = []
    names = set()
    for row in rows:
        name = row["target"].strip()
        if name == "" or name in names:
            raise ValueError("Empty or repeated target name: " + name)
        names.add(name)

        row["target"] = name
        row["ra_deg"] = float(row["ra_deg"])
        row["dec_deg"] = float(row["dec_deg"])
        row["distance_mpc"] = float(row["distance_mpc"])
        if row.get("kind") == "globular_cluster":
            row["radius_arcmin"] = float(cluster_radius_arcmin)
            row["match_radius_arcsec"] = match_radius_arcsec
        else:
            row["radius_arcmin"] = float(row.get("radius_arcmin") or default_radius)
            row["match_radius_arcsec"] = row["radius_arcmin"] * 60

        for column in ("ra_deg", "dec_deg", "distance_mpc", "radius_arcmin"):
            if not math.isfinite(row[column]):
                raise ValueError(name + ": invalid " + column)
        if not 0 <= row["ra_deg"] < 360:
            raise ValueError(name + ": right ascension must be between 0 and 360 degrees.")
        if not -90 <= row["dec_deg"] <= 90:
            raise ValueError(name + ": declination must be between -90 and 90 degrees.")
        if row["distance_mpc"] <= 0 or not 0 < row["radius_arcmin"] <= 60:
            raise ValueError(name + ": check the distance and search radius.")

        if row["distance_mpc"] > max_distance:
            print(name, "skipped: beyond", max_distance, "Mpc")
            continue
        targets.append(row)

    if not targets:
        raise ValueError("No targets remain after the distance cut.")
    return targets


def read_votable(content):
    # The service can send an error inside an XML reply.
    root = ET.fromstring(content)
    for entry in root.iter():
        if entry.tag.split("}")[-1] not in ("INFO", "PARAM"):
            continue
        name = entry.attrib.get("name", "").upper()
        status = entry.attrib.get("value", "").upper()
        if name == "ERROR" or (name == "QUERY_STATUS" and status in ("ERROR", "OVERFLOW")):
            raise ValueError("Service error: " + "".join(entry.itertext()).strip())
    table = parse_single_table(io.BytesIO(content)).to_table()
    if len(table) >= max_rows:
        raise ValueError("The query reached the row limit. Use a smaller search region.")
    return table


def get_table(session, url, params, filename, offline=False, reuse_saved=True):
    # Use the saved reply when available.
    if reuse_saved and os.path.isfile(filename):
        with open(filename, "rb") as f:
            return read_votable(f.read())
    if offline:
        raise FileNotFoundError("There is no saved reply for this search.")

    if url in (csc_url, webchaser_url):
        response = session.post(url, data=params, timeout=(15, 90))
    else:
        response = session.get(url, params=params, timeout=(15, 90))
    response.raise_for_status()
    table = read_votable(response.content)
    with open(filename, "wb") as f:
        f.write(response.content)
    return table


def archive_observations(table, allowed_instruments=("ACIS-I", "ACIS-S", "HRC-I")):
    required = {"ObsId", "Instrument", "Exposure", "RA", "Dec", "obs_date", "target_name", "Grating"}
    if not required.issubset(table.colnames):
        raise ValueError("Unexpected archive columns: " + ", ".join(table.colnames))
    unit = table["Exposure"].unit
    if unit is None:
        raise ValueError("The archive did not specify the exposure unit.")
    factor = u.Unit(unit).to(u.ks)
    observations = {}
    for row in table:
        instrument = str(row["Instrument"]).strip()
        if instrument not in allowed_instruments:
            continue
        obsid = int(row["ObsId"])
        exposure = float(row["Exposure"]) * factor
        if not math.isfinite(exposure) or exposure < 0:
            raise ValueError(f"Invalid exposure for ObsID {obsid}")
        item = {}
        item["obsid"] = obsid
        item["instrument"] = instrument
        item["exposure_ks"] = round(exposure, 8)
        item["obs_date"] = str(row["obs_date"])
        item["archive_target"] = str(row["target_name"])
        item["aimpoint_ra_deg"] = float(row["RA"])
        item["aimpoint_dec_deg"] = float(row["Dec"])
        item["grating"] = str(row["Grating"])

        # Several image files can belong to the same observation.
        if obsid in observations:
            old = observations[obsid]
            if old["instrument"] != instrument or not math.isclose(old["exposure_ks"], exposure, abs_tol=0.001):
                raise ValueError(f"Conflicting archive records for ObsID {obsid}; review the raw response.")
        else:
            observations[obsid] = item
    return observations


def sky_box(ra, dec, radius_arcmin):
    # Query a box first, then use sky separations to keep the circle.
    radius_deg = radius_arcmin / 60
    dec_min = max(-90, dec - radius_deg)
    dec_max = min(90, dec + radius_deg)
    dec_condition = f"m.dec BETWEEN {dec_min:.12f} AND {dec_max:.12f}"

    # A circle touching a pole can include every right ascension.
    if abs(dec) + radius_deg >= 90:
        return dec_condition

    # Allow for the change in RA spacing near the poles.
    ratio = math.sin(math.radians(radius_deg)) / math.cos(math.radians(dec))
    ra_width = math.degrees(math.asin(min(1, ratio)))
    ra_min = ra - ra_width
    ra_max = ra + ra_width

    # Right ascension wraps from 360 degrees back to zero.
    if ra_min < 0:
        ra_condition = f"(m.ra >= {ra_min + 360:.12f} OR m.ra <= {ra_max:.12f})"
    elif ra_max >= 360:
        ra_condition = f"(m.ra >= {ra_min:.12f} OR m.ra <= {ra_max - 360:.12f})"
    else:
        ra_condition = f"m.ra BETWEEN {ra_min:.12f} AND {ra_max:.12f}"
    return f"({dec_condition}) AND ({ra_condition})"


def csc_query(target):
    # Join each source to its observation records.
    match_radius = target.get("match_radius_arcsec", target["radius_arcmin"] * 60)
    bounds = sky_box(target["ra_deg"], target["dec_deg"], match_radius / 60)
    return f"""SELECT DISTINCT TOP {max_rows}
        m.name,m.ra,m.dec,o.obsid,o.obi,o.region_id,o.livetime,o.detector
        FROM csc22.master_source m, csc22.master_stack_assoc a,
             csc22.stack_source s, csc22.stack_observation_assoc b,
             csc22.observation_source o
        WHERE a.match_type='u' AND m.name=a.name
        AND s.detect_stack_id=a.detect_stack_id AND s.region_id=a.region_id
        AND s.detect_stack_id=b.detect_stack_id AND s.region_id=b.region_id
        AND b.obsid=o.obsid AND b.obi=o.obi AND b.region_id=o.region_id
        AND {bounds}
        ORDER BY m.name,o.obsid,o.obi,o.region_id"""


def csc_sources(table, target):
    required = {"name", "ra", "dec", "obsid", "obi", "region_id", "livetime", "detector"}
    if not required.issubset(table.colnames):
        raise ValueError("Unexpected CSC columns: " + ", ".join(table.colnames))
    center = SkyCoord(target["ra_deg"], target["dec_deg"], unit="deg")
    positions = SkyCoord(table["ra"], table["dec"], unit="deg")
    separations = center.separation(positions).arcsec
    match_radius = target.get("match_radius_arcsec", target["radius_arcmin"] * 60)
    time_unit = table["livetime"].unit
    if time_unit is None:
        raise ValueError("The CSC did not specify the livetime unit.")
    factor = u.Unit(time_unit).to(u.ks)
    sources = {}
    for row, separation in zip(table, separations):
        if not math.isfinite(separation) or separation > match_radius + 1e-6:
            continue
        name = str(row["name"])
        obsid = int(row["obsid"])
        obi = int(row["obi"])
        region = int(row["region_id"])
        key = (name, obsid, obi, region)
        if getattr(row["livetime"], "mask", False):
            livetime = ""
        else:
            livetime = round(float(row["livetime"]) * factor, 8)
        item = {}
        item["source_id"] = name
        item["source_ra_deg"] = float(row["ra"])
        item["source_dec_deg"] = float(row["dec"])
        item["obsid"] = obsid
        item["obi"] = obi
        item["region_id"] = region
        item["detector"] = str(row["detector"])
        item["source_livetime_ks"] = livetime
        item["separation_arcmin"] = round(float(separation) / 60, 7)
        item["separation_arcsec"] = round(float(separation), 7)
        item["match_radius_arcsec"] = match_radius
        item["lightcurve_status"] = "not_checked"
        sources[key] = item
    return list(sources.values())


def cross_check(target, observations, sources, center_obsids, archive_ok=True, csc_ok=True, center_ok=True):
    # Count each CSC source once per observation.
    sources_per_obsid = {}
    source_names = set()
    for source in sources:
        obsid = source["obsid"]
        source_names.add(source["source_id"])
        if obsid not in sources_per_obsid:
            sources_per_obsid[obsid] = set()
        sources_per_obsid[obsid].add(source["source_id"])

    # Keep observations that appear in either system.
    obsids = list(observations)
    for obsid in sources_per_obsid:
        if obsid not in observations:
            obsids.append(obsid)
    obsids.sort()

    rows = []
    matched = 0
    for obsid in obsids:
        in_archive = obsid in observations

        row = {}
        row["target"] = target["target"]
        row["obsid"] = obsid
        for column in ("instrument", "exposure_ks", "obs_date", "archive_target",
                       "aimpoint_ra_deg", "aimpoint_dec_deg", "grating"):
            row[column] = ""
            if in_archive:
                row[column] = observations[obsid][column]

        row["center_covered"] = "unknown"
        if center_ok:
            row["center_covered"] = obsid in center_obsids

        row["csc_source_count"] = ""
        if csc_ok:
            count = len(sources_per_obsid.get(obsid, []))
            row["csc_source_count"] = count
            if archive_ok and in_archive and count > 0:
                matched += 1
        row["archive_link"] = f"https://cda.harvard.edu/chaser/?obsid={obsid}"
        rows.append(row)

    # Leave failed lookups blank.
    summary = {}
    for column in ("target", "kind", "catalogue", "catalogue_id", "ra_deg", "dec_deg",
                   "distance_mpc", "radius_arcmin"):
        summary[column] = target.get(column, "")
    if target.get("kind") == "globular_cluster":
        summary["match_radius_arcsec"] = target.get("match_radius_arcsec", 5)
        summary["total_exposure_ks"] = ""
        summary["exposure_basis"] = "field_overlap"
        summary["obsids"] = ""
        summary["center_exposure_ks"] = ""
        summary["center_obsids"] = ""
        summary["csc_source_ids"] = ""
    summary["archive_status"] = "failed"
    if archive_ok:
        summary["archive_status"] = "ok"
    summary["csc_status"] = "failed"
    if csc_ok:
        summary["csc_status"] = "ok"
    summary["center_status"] = "failed"
    if center_ok:
        summary["center_status"] = "ok"
    for column in ("n_observations", "n_center_observations", "total_overlap_exposure_ks",
                   "longest_observation_ks", "longest_center_observation_ks",
                   "n_csc_sources", "n_csc_observations"):
        summary[column] = ""

    if archive_ok:
        exposures = []
        center_exposures = []
        for obsid, observation in observations.items():
            exposures.append(observation["exposure_ks"])
            if obsid in center_obsids:
                center_exposures.append(observation["exposure_ks"])

        summary["n_observations"] = len(observations)
        summary["total_overlap_exposure_ks"] = round(sum(exposures), 6)
        summary["longest_observation_ks"] = max(exposures, default=0)
        if center_ok:
            summary["n_center_observations"] = len(center_exposures)
            summary["longest_center_observation_ks"] = max(center_exposures, default=0)
            if target.get("kind") == "globular_cluster":
                summary["center_exposure_ks"] = round(sum(center_exposures), 6)
                covered = []
                for obsid in sorted(observations):
                    if obsid in center_obsids:
                        covered.append(str(obsid))
                summary["center_obsids"] = "; ".join(covered)

    if csc_ok:
        summary["n_csc_sources"] = len(source_names)
        summary["n_csc_observations"] = len(sources_per_obsid)
        if target.get("kind") == "globular_cluster":
            summary["csc_source_ids"] = "; ".join(sorted(source_names))
    if target.get("kind") == "globular_cluster" and archive_ok:
        summary["total_exposure_ks"] = summary["total_overlap_exposure_ks"]
        numbers = []
        for obsid in sorted(observations):
            numbers.append(str(obsid))
        summary["obsids"] = "; ".join(numbers)
    summary["n_both"] = matched
    return rows, summary


def webchaser_query(obsids):
    numbers = []
    for obsid in sorted(set(obsids)):
        numbers.append(str(int(obsid)))
    if not numbers:
        raise ValueError("There are no ObsIDs to look up.")
    numbers = ",".join(numbers)
    return f"""SELECT obsid,instrument,exposure_time,target_name,status,start_date
               FROM cxc.observation WHERE obsid IN ({numbers})"""


def webchaser_observations(table):
    required = {"obsid", "instrument", "exposure_time", "target_name", "status", "start_date"}
    if not required.issubset(table.colnames):
        raise ValueError("Unexpected observation catalogue columns.")
    if table["exposure_time"].unit is None:
        raise ValueError("The observation catalogue did not give an exposure unit.")
    factor = u.Unit(table["exposure_time"].unit).to(u.ks)
    observations = {}
    for row in table:
        obsid = int(row["obsid"])
        exposure = float(row["exposure_time"]) * factor
        if not math.isfinite(exposure) or exposure < 0:
            raise ValueError(f"Invalid observation catalogue exposure for {obsid}")
        item = {}
        item["instrument"] = str(row["instrument"])
        item["exposure_ks"] = round(exposure, 8)
        item["target"] = str(row["target_name"])
        item["status"] = str(row["status"])
        item["date"] = str(row["start_date"])
        observations[obsid] = item
    return observations


def compare_webchaser(target, rows, catalogue, webchaser_ok, csc_ok):
    checks = []
    for row in rows:
        obsid = row["obsid"]
        found = obsid in catalogue
        if not webchaser_ok:
            status = "webchaser_query_failed"
        elif not csc_ok:
            status = "csc_query_failed"
        elif found and row["csc_source_count"] > 0:
            status = "both"
        elif found:
            status = "webchaser_only_no_csc_source_in_region"
        else:
            status = "not_in_webchaser_review"

        check = {}
        check["target"] = target["target"]
        check["obsid"] = obsid
        check["crosscheck"] = status
        for column in ("instrument", "exposure_ks", "target", "status", "date"):
            check["webchaser_" + column] = ""
            if found:
                check["webchaser_" + column] = catalogue[obsid][column]
        check["csc_source_count"] = row["csc_source_count"]
        check["footprint_instrument"] = row["instrument"]
        check["footprint_exposure_ks"] = row["exposure_ks"]
        check["instrument_agrees"] = ""
        check["exposure_difference_ks"] = ""
        check["exposure_agrees"] = ""

        if found and row["exposure_ks"] != "":
            difference = catalogue[obsid]["exposure_ks"] - row["exposure_ks"]
            check["instrument_agrees"] = catalogue[obsid]["instrument"] == row["instrument"]
            check["exposure_difference_ks"] = round(difference, 8)
            check["exposure_agrees"] = abs(difference) <= 0.01000001  # rounding to 0.01 ks
        checks.append(check)
    return checks


def save_csv(filename, rows, columns):
    with open(filename, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=columns)
        w.writeheader()
        w.writerows(rows)




def find_observations(session, target, allowed_instruments, reuse_saved):
    observations = {}
    center = set()
    archive_ok = False
    center_ok = False
    errors = []
    ra, dec, radius = target["ra_deg"], target["dec_deg"], target["radius_arcmin"]

    # Search the field, then check the cluster position.
    searches = (("archive", radius / 60), ("center", 0))
    instruments = ",".join(sorted(allowed_instruments))
    for service, size in searches:
        try:
            params = {}
            params["POS"] = f"{ra:.12f},{dec:.12f}"
            params["SIZE"] = size
            params["inst"] = instruments
            saved = f"saved_queries/{service}_csc22_{ra}_{dec}_{radius}.xml"
            if target.get("kind") == "globular_cluster":
                saved = f"saved_queries/{service}_csc22_{ra}_{dec}_{size:g}_{instruments}.xml"
            table = get_table(session, archive_url, params, saved, reuse_saved=reuse_saved)
            found = archive_observations(table, allowed_instruments)
            if service == "archive":
                observations = found
                archive_ok = True
            else:
                center = set(found)
                center_ok = True
        except (requests.RequestException, ValueError, OSError, ET.ParseError) as error:
            print(target["target"], service, "failed:", error, flush=True)
            errors.append({"target": target["target"], "service": service, "error": str(error)})
    return observations, center, archive_ok, center_ok, errors


def find_sources(session, target, reuse_saved):
    try:
        params = {}
        params["REQUEST"] = "doQuery"
        params["LANG"] = "ADQL"
        params["FORMAT"] = "votable"
        params["QUERY"] = csc_query(target)
        params["MAXREC"] = max_rows
        ra, dec, radius = target["ra_deg"], target["dec_deg"], target["radius_arcmin"]
        saved = f"saved_queries/csc_csc22_{ra}_{dec}_{radius}.xml"
        match_radius = target.get("match_radius_arcsec", radius * 60)
        if match_radius != radius * 60:
            saved = f"saved_queries/csc_match_{ra}_{dec}_{match_radius:g}arcsec.xml"
            # A saved wider query also contains the 5 arcsec candidates.
            if reuse_saved and not os.path.isfile(saved):
                for wider_radius in (radius, 3.0):
                    wider = f"saved_queries/csc_csc22_{ra}_{dec}_{wider_radius}.xml"
                    if match_radius <= wider_radius * 60 and os.path.isfile(wider):
                        saved = wider
                        break
        table = get_table(session, csc_url, params, saved, reuse_saved=reuse_saved)
        return csc_sources(table, target), True, []
    except (requests.RequestException, ValueError, OSError, ET.ParseError) as error:
        print(target["target"], "CSC failed:", error, flush=True)
        return [], False, [{"target": target["target"], "service": "csc", "error": str(error)}]


def find_webchaser(session, target, obsids, reuse_saved):
    if not obsids:
        return {}, True, []
    try:
        params = {}
        params["REQUEST"] = "doQuery"
        params["LANG"] = "ADQL"
        params["FORMAT"] = "votable"
        params["QUERY"] = webchaser_query(obsids)
        params["MAXREC"] = max_rows
        ra, dec, radius = target["ra_deg"], target["dec_deg"], target["radius_arcmin"]
        saved = f"saved_queries/webchaser_{ra}_{dec}_{radius}.xml"
        from_saved = reuse_saved and os.path.isfile(saved)
        table = get_table(session, webchaser_url, params, saved, reuse_saved=reuse_saved)
        catalogue = webchaser_observations(table)
        if from_saved and not set(obsids).issubset(catalogue):
            table = get_table(session, webchaser_url, params, saved, reuse_saved=False)
            catalogue = webchaser_observations(table)
        selected = {}
        for obsid in obsids:
            if obsid in catalogue:
                selected[obsid] = catalogue[obsid]
        return selected, True, []
    except (requests.RequestException, ValueError, OSError, ET.ParseError) as error:
        print(target["target"], "WebChaSeR catalogue failed:", error, flush=True)
        return {}, False, [{"target": target["target"], "service": "webchaser", "error": str(error)}]


def target_order(row):
    if row.get("kind") == "globular_cluster":
        exposure = row["total_exposure_ks"]
    else:
        exposure = row["total_overlap_exposure_ks"]
    failed = row["archive_status"] != "ok"
    missing = exposure == ""
    value = float(exposure or 0)
    return failed, missing, -value, row["target"]


def rank_targets(summary):
    summary.sort(key=target_order)
    exposure_column = "total_overlap_exposure_ks"
    if summary[0].get("kind") == "globular_cluster":
        exposure_column = "total_exposure_ks"

    previous_total = None
    rank = ""
    for position, row in enumerate(summary, start=1):
        row["rank"] = ""
        if row["archive_status"] != "ok" or row[exposure_column] == "":
            continue
        total = float(row[exposure_column])
        if total <= 0:
            continue
        if total != previous_total:
            rank = position
            previous_total = total
        row["rank"] = rank

    first_columns = ["rank", "target", exposure_column]
    if "center_exposure_ks" in summary[0]:
        first_columns.extend(["center_exposure_ks", "radius_arcmin", "match_radius_arcsec"])
    columns = list(first_columns)
    for column in summary[0]:
        if column not in first_columns:
            columns.append(column)
    return columns


def save_results(output_folder, summary, observations, sources, webchaser_checks, errors):
    ranked_columns = rank_targets(summary)
    order = {}
    for position, row in enumerate(summary):
        order[row["target"]] = position
    observations.sort(key=lambda row: (order[row["target"]], row["obsid"]))
    sources.sort(key=lambda row: (order[row["target"]], row["separation_arcsec"],
                                  row["source_id"], row["obsid"], row["obi"], row["region_id"]))
    webchaser_checks.sort(key=lambda row: (order[row["target"]], row["obsid"]))

    observation_columns = ["target", "obsid", "instrument", "exposure_ks", "obs_date","archive_target", "aimpoint_ra_deg", "aimpoint_dec_deg",
                           "grating", "center_covered", "csc_source_count", "archive_link"]
    source_columns = ["target", "source_id", "source_ra_deg", "source_dec_deg", "obsid",
                      "obi", "region_id", "detector", "source_livetime_ks", "separation_arcmin", "separation_arcsec", "match_radius_arcsec", "lightcurve_status"]
    save_csv(f"{output_folder}/ranked_targets.csv", summary, ranked_columns)
    save_csv(f"{output_folder}/observations.csv", observations, observation_columns)
    save_csv(f"{output_folder}/sources.csv", sources, source_columns)
    save_csv(f"{output_folder}/errors.csv", errors, ["target", "service", "error"])
    webchaser_columns = ["target", "obsid", "crosscheck", "webchaser_instrument","webchaser_exposure_ks", "webchaser_target", "webchaser_status", "webchaser_date",
                        "csc_source_count", "footprint_instrument", "footprint_exposure_ks","instrument_agrees", "exposure_difference_ks", "exposure_agrees"]
    save_csv(f"{output_folder}/webchaser_check.csv", webchaser_checks, webchaser_columns)
## end