## Make repeatable light curves with known events
import os
import numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.makedirs("ascii_test", exist_ok=True)

rng = np.random.default_rng(42)

n = 9000
dt = 10.0


def write_lc(name, counts, exposure=None):
    """Save raw bin edges, counts and usable exposure in eight columns."""
    d = np.zeros((len(counts), 8))
    d[:, 1] = np.arange(len(counts)) * dt
    d[:, 3] = d[:, 1] + dt
    d[:, 4] = counts
    d[:, 7] = dt if exposure is None else exposure
    np.savetxt(f"ascii_test/{name}_lc_ascii.txt", d)


def make_tests():
    """Write the examples, injected dips and steady-source controls."""
    write_lc("cons", rng.poisson(0.02, n))

    c = rng.poisson(0.02, n)
    c[4500:5000] = rng.poisson(0.08, 500)
    write_lc("fl", c)

    for depth in (10, 25, 50, 75, 100):
        for duration_ks in (1, 5, 10):
            for trial in range(20):
                c = rng.poisson(0.04, n)

                start = 3000
                length = int(duration_ks * 1000 / dt)
                end = start + length

                dip_mean = 0.04 * (1 - depth / 100)
                c[start:end] = rng.poisson(dip_mean, length)

                name = f"dip_{depth}pct_trial{trial}_{duration_ks}ks"
                write_lc(name, c)

    c = rng.poisson(0.04, n)
    e = np.full(n, dt)
    c[2000:3000] = 0
    e[2000:3000] = 0
    write_lc("g", c, e)

    write_lc("0", np.zeros(n))

    for k in range(200):
        write_lc(f"test_null_{k:03d}", rng.poisson(0.02, n))

    c = rng.poisson(0.04, n)
    c[3000:3500] = 0
    c[6000:6500] = rng.poisson(0.10, 500)
    write_lc("both", c)

    dip_null_rng = np.random.default_rng(20261025)
    for k in range(200):
        write_lc(f"test_dip_null_{k:03d}", dip_null_rng.poisson(0.04, n))


if __name__ == "__main__":
    make_tests()
