import os
from pathlib import Path
import signal
import subprocess
import sys
from time import monotonic, sleep, strftime

def readings():
    with open("/proc/meminfo") as stream:
        memory = next(int(line.split()[1]) for line in stream if line.startswith("MemAvailable:"))
    temperatures = [
        int(sensor.read_text()) / 1000
        for name in Path("/sys/class/hwmon").glob("hwmon*/name")
        if name.read_text().strip() == "coretemp"
        for sensor in name.parent.glob("temp*_input")
    ]
    if not temperatures:
        raise RuntimeError("CPU temperature unavailable")
    return memory / 1048576, max(temperatures)

def run(argv):
    child = None
    paused_since = None
    affinity = sorted(os.sched_getaffinity(0))[:4]
    os.sched_setaffinity(0, affinity)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
        env[name] = "1"
    try:
        while child is None or child.poll() is None:
            ram, temperature = readings()
            ready = ram >= 6 and temperature <= 82
            if child is None and ready:
                print(f"{strftime('%FT%T%z')} start CPUs={affinity} RAM={ram:.2f} GiB CPU={temperature:.1f} °C", flush=True)
                child = subprocess.Popen(argv, env=env, start_new_session=True)
            elif child is not None and not ready and paused_since is None:
                os.killpg(child.pid, signal.SIGSTOP)
                paused_since = monotonic()
                print(f"{strftime('%FT%T%z')} pause RAM={ram:.2f} GiB CPU={temperature:.1f} °C", flush=True)
            elif paused_since is not None and ready and monotonic() - paused_since >= 10:
                os.killpg(child.pid, signal.SIGCONT)
                paused_since = None
                print(f"{strftime('%FT%T%z')} resume RAM={ram:.2f} GiB CPU={temperature:.1f} °C", flush=True)
            sleep(1)
    finally:
        if child is not None and child.poll() is None:
            os.killpg(child.pid, signal.SIGKILL)
            child.wait()
    return child.returncode

if __name__ == "__main__":
    sys.exit(run(sys.argv[1:]))
