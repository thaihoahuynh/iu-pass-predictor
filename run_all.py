"""Regenerate every figure and table in the report. Grows day by day."""
import subprocess
import sys

STEPS = [
    [sys.executable, "-m", "iupass.fetch", "celestrak"],   # uses cached snapshot
    [sys.executable, "-m", "iupass.fetch", "summary"],
]

if __name__ == "__main__":
    for cmd in STEPS:
        print(">>", " ".join(cmd[1:]))
        subprocess.run(cmd, check=True)
