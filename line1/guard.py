#!/usr/bin/env python3
"""Run a low-priority child; pause it whenever the workstation needs headroom."""

import glob
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

GIB_KIB = 1024 * 1024


def metrics():
    with open("/proc/meminfo") as stream:
        ram = next(int(line.split()[1]) / GIB_KIB for line in stream
                   if line.startswith("MemAvailable:"))
    temperatures = []
    for name in glob.glob("/sys/class/hwmon/hwmon*/name"):
        path = Path(name)
        if path.read_text().strip() in {"coretemp", "k10temp", "zenpower"}:
            temperatures.extend(int(p.read_text()) / 1000
                                for p in path.parent.glob("temp*_input"))
    if not temperatures:
        raise RuntimeError("No CPU temperature sensor found")
    return os.getloadavg()[0], ram, max(temperatures)


def run(argv):
    child = None
    paused = False
    previous = None
    try:
        while child is None or child.poll() is None:
            load, ram, temperature = metrics()
            ready = load <= 10 and ram >= 10 and temperature < 78
            if child is not None and not paused:
                ready = load <= 10 and ram >= 10 and temperature < 80
            state = "run" if ready else "wait"
            if state != previous or not ready:
                print(f"{time.strftime('%FT%TZ', time.gmtime())} {state}: "
                      f"load={load:.2f} available={ram:.2f} GiB cpu={temperature:.1f} C",
                      flush=True, file=sys.stderr)
                previous = state
            if ready and child is None:
                environment = os.environ.copy()
                for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                             "NUMEXPR_NUM_THREADS"):
                    environment[name] = "1"
                child = subprocess.Popen(["nice", "-n", "15", "ionice", "-c", "3", *argv],
                                         env=environment, start_new_session=True)
            elif ready and paused:
                os.killpg(child.pid, signal.SIGCONT)
                paused = False
            elif not ready and child is not None and not paused:
                os.killpg(child.pid, signal.SIGSTOP)
                paused = True
            time.sleep(3 if ready else 12)
    finally:
        if child is not None and child.poll() is None:
            os.killpg(child.pid, signal.SIGKILL)
            child.wait()
    return child.returncode


if __name__ == "__main__":
    sys.exit(run(sys.argv[1:]))
