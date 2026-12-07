"""Regenerate every figure and table of the report from the committed data snapshot.

    .venv\\Scripts\\python run_all.py            # no network access needed (all data cached)
    .venv\\Scripts\\python run_all.py --tests    # also run the regression tests
    .venv\\Scripts\\python run_all.py --tests --offline   # a cache miss is an error, never a download

New data are fetched only by explicit commands (python -m iupass.fetch celestrak --refresh,
python -m iupass.fetch spacetrack, python -m iupass.satnogs candidates / select).
"""
import os
import subprocess
import sys
import time

PY = sys.executable
ENV = {**os.environ, "PYTHONIOENCODING": "utf-8"}   # Windows consoles/pipes default to cp1252
STEPS = [
    ("WP1 TLE snapshot + manifest (cache only)", [PY, "-m", "iupass.fetch", "celestrak"]),
    ("WP1 orbital-period sanity table", [PY, "-m", "iupass.fetch", "summary"]),
    ("WP1 perigee vs inclination figure", [PY, "-c", "from iupass.plots import wp1_perigee_inclination as f; f()"]),
    ("WP2 frames vs skyfield", [PY, "-m", "iupass.frames"]),
    ("WP2 Kepler vs SGP4 + J2 check", [PY, "-m", "iupass.kepler"]),
    ("WP3 7-day pass schedule + Doppler + figures", [PY, "-m", "iupass.passes"]),
    ("WP4 TLE age vs pointing error", [PY, "-m", "iupass.tle_age"]),
    ("WP5 nearest SatNOGS stations (cached list)", [PY, "-m", "iupass.satnogs", "--offline", "stations"]),
    ("WP5 candidate table (cache only)", [PY, "-m", "iupass.satnogs", "--offline", "candidates"]),
    ("WP5 selected observations + waterfalls (cache only)", [PY, "-m", "iupass.satnogs", "--offline", "select"]),
    ("WP5 tier 1 windows + tier 2 waterfall Doppler fits", [PY, "-m", "iupass.wp5"]),
    ("Demo animation", [PY, "demo/animate_pass.py"]),
]

if __name__ == "__main__":
    if "--offline" in sys.argv:
        ENV["IUPASS_OFFLINE"] = "1"
    if "--tests" in sys.argv:
        STEPS.append(("Regression tests", [PY, "-m", "pytest", "-q", "-W", "ignore::DeprecationWarning"]))
    t_all = time.time()
    for label, cmd in STEPS:
        print(f"\n===== {label} =====", flush=True)
        t = time.time()
        subprocess.run(cmd, check=True, env=ENV)
        print(f"----- done in {time.time() - t:.1f} s", flush=True)
    print(f"\nAll steps finished in {time.time() - t_all:.0f} s")
