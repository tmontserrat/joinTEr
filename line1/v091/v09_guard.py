#!/usr/bin/env python3
"""Workstation resource protection & logging for LINEpedia v0.9."""
from datetime import datetime
import os
from pathlib import Path
import shutil
import subprocess
from time import sleep

V09_ROOT = Path(__file__).resolve().parent
LOG_DIR = Path(os.environ.get("JOINTER_LOG_DIR", str(Path.cwd() / "logs")))


def mem_available_gib():
    with open("/proc/meminfo") as f:
        for line in f:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / (1024.0 * 1024.0)
    return 0.0


def disk_free_gib(path=None):
    target = path or V09_ROOT
    usage = shutil.disk_usage(target)
    return usage.free / (1024.0 ** 3)


def max_cpu_temp_c():
    temps = []
    try:
        out = subprocess.check_output(["sensors"], text=True, stderr=subprocess.DEVNULL)
        for line in out.splitlines():
            if "Package id" in line or "Core " in line:
                if ":" in line:
                    rhs = line.split(":", 1)[1].strip()
                    tok = rhs.split()[0] if rhs else ""
                    if tok.startswith("+") and "°C" in tok:
                        try:
                            temps.append(float(tok.lstrip("+").split("°C")[0]))
                        except ValueError:
                            pass
    except Exception:
        pass
    if not temps:
        for p in Path("/sys/class/thermal").glob("thermal_zone*/temp"):
            try:
                v = int(p.read_text().strip()) / 1000.0
                if 10.0 < v < 120.0:
                    temps.append(v)
            except Exception:
                pass
    return max(temps) if temps else 0.0


def other_heavy_processes():
    """Count non-self processes using >= 50% CPU."""
    my_pid = os.getpid()
    count = 0
    try:
        out = subprocess.check_output(["ps", "-eo", "pid,pcpu,comm", "--no-headers"], text=True)
        for line in out.splitlines():
            parts = line.split()
            if len(parts) >= 3:
                pid = int(parts[0])
                pcpu = float(parts[1])
                if pid != my_pid and pcpu >= 50.0:
                    count += 1
    except Exception:
        pass
    return count


def recommended_workers(max_workers=4):
    heavy = other_heavy_processes()
    return min(max_workers, 2 if heavy > 0 else 4)


def check_and_log(tag, stage="main", min_mem_gib=10.0, min_disk_gib=20.0):
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log_path = LOG_DIR / f"resources_{stage}.tsv"
    if not log_path.exists():
        log_path.write_text("timestamp\ttag\tload1\tmem_avail_gib\tdisk_free_gib\tmax_temp_c\theavy_other\n")
    while True:
        load1 = os.getloadavg()[0]
        mem = mem_available_gib()
        disk = disk_free_gib()
        temp = max_cpu_temp_c()
        heavy = other_heavy_processes()
        ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        with log_path.open("a") as f:
            f.write(f"{ts}\t{tag}\t{load1:.2f}\t{mem:.2f}\t{disk:.2f}\t{temp:.1f}\t{heavy}\n")
        if temp >= 90.0:
            raise RuntimeError(f"CRITICAL TEMPERATURE {temp:.1f} C >= 90 C; stopping safely!")
        if disk < min_disk_gib:
            raise RuntimeError(f"LOW DISK {disk:.2f} GiB < {min_disk_gib} GiB; stopping safely!")
        if temp >= 85.0:
            print(f"[RESOURCE GUARD] Temp {temp:.1f} C >= 85 C; cooling until <= 75 C...", flush=True)
            while max_cpu_temp_c() > 75.0:
                sleep(10.0)
            continue
        if mem < min_mem_gib:
            print(f"[RESOURCE GUARD] MemAvailable {mem:.2f} GiB < {min_mem_gib} GiB; waiting...", flush=True)
            sleep(5.0)
            continue
        return dict(load1=load1, mem_avail_gib=mem, disk_free_gib=disk, max_temp_c=temp, heavy_other=heavy)


if __name__ == "__main__":
    print(check_and_log("selftest", stage="init"))
