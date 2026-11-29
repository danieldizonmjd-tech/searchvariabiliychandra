## Check the fake-data classifications and recovery rates
import csv
import os

os.chdir(os.path.dirname(os.path.abspath(__file__)))
window_limit = 0.05


def check_examples(rows):
    """Compare the example classifications with their injected events."""
    print("Window-based example labels:")

    expected = {"cons": "no_event","fl": "flare","d": "dip","g": "no_event","0": "empty","both": "both"}

    for r in rows:
        name = r["source_obsid"]

        if name in expected:
            want = expected[name]
            got = r["event_type"]

            if got == want:
                status = "PASS"
            else:
                status = "FAIL"

            print(status, name, "got", got, "expected", want,
                  "peak", r["peak_sigma"])


def check_controls(rows):
    """Count false alarms separately at each baseline count rate."""
    for prefix, counts_per_ks in (("test_null_", 2), ("test_dip_null_", 4)):
        nulls = []
        for r in rows:
            if r["source_obsid"].startswith(prefix):
                nulls.append(r)

        if not nulls:
            print(f"\nNo {counts_per_ks} counts/ks controls. Run fakedata.py and lightcurves.py.")
            continue

        single_flagged = 0
        window_flagged = 0
        simulated_flagged = 0

        for r in nulls:
            if float(r["p_global"]) < 0.05:
                single_flagged += 1

            name = r["source_obsid"]
            with open(f"../outputplots/windows/{name}.csv", newline="") as f:
                windows = list(csv.DictReader(f))

            if not windows or "p_simulated" not in windows[0]:
                raise ValueError("Run the updated lightcurves.py before null.py.")

            old_flag = False
            simulated_flag = False

            for w in windows:
                if float(w["p_windows"]) < 0.05:
                    old_flag = True
                if float(w["p_simulated"]) < window_limit:
                    simulated_flag = True

            if old_flag:
                window_flagged += 1
            if simulated_flag:
                simulated_flagged += 1

        print(f"\nSteady controls at {counts_per_ks} counts/ks ({len(nulls)} curves):")
        print("Single bins:", single_flagged, "flagged")
        print("Windows, old correction (p < 0.05):", window_flagged, "flagged")
        print(f"Windows, simulations (p < {window_limit}):", simulated_flagged, "flagged")


def check_dips():
    """Count injected dips recovered at their known times."""
    print(f"\nDip recovery: old p < 0.05; simulations p < {window_limit}:")
    for depth in (10, 25, 50, 75, 100):
        for duration_ks in (1, 5, 10):
            found = 0
            old_found = 0

            for trial in range(20):
                name = f"dip_{depth}pct_trial{trial}_{duration_ks}ks"
                filename = f"../outputplots/windows/{name}.csv"

                with open(filename, newline="") as f:
                    for r in csv.DictReader(f):
                        if r["kind"] != "dip":
                            continue

                        if "p_simulated" not in r:
                            raise ValueError("Run the updated lightcurves.py before null.py.")

                        start = float(r["start_ks"])
                        end = float(r["end_ks"])

                        if start < 30 + duration_ks and end > 30:
                            if float(r["p_windows"]) < 0.05:
                                old_found += 1
                            if float(r["p_simulated"]) < window_limit:
                                found += 1
                            break

            rate = 100 * found / 20

            print(f"{depth}% dip, {duration_ks} ks: old {old_found}/20, simulations {found}/20 ({rate:.0f}%)")


if __name__ == "__main__":
    with open("../outputplots/summary.csv", newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or "p_dip_simulated" not in reader.fieldnames:
            raise ValueError("Run the updated lightcurves.py on the fake data before null.py.")
        rows = list(reader)
    check_examples(rows)
    check_controls(rows)
    check_dips()
