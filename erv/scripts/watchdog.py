#!/usr/bin/env python3
"""
Workstation Resource & Thermal Watchdog for HERVarium v0.7.

Enforces:
  - Total threads <= 6 (and OMP/MKL/OPENBLAS=1)
  - 1-min load + workers <= 12
  - MemAvailable >= 8.0 GiB (accounting for est_mem_per_worker_gib when launching workers)
  - Swap growth <= 1.0 GiB above initial baseline
  - CPU temperature <= 85 C (SIGSTOP active worker PIDs at >= 85 C, SIGCONT only at <= 75 C)
    If temperature cannot be read, cap workers at <= 3.
  - Free disk >= 20.0 GiB on target SSD before writing large outputs
  - Logs one row per check to logs/resources_<YYYYMMDD>.tsv
"""

import concurrent.futures
import datetime
import os
import re
import shutil
import signal
import subprocess
import threading
import time

DEFAULT_DISK_PATH = os.environ.get("JOINTER_DISK_PATH", ".")
MAX_TEMP_STOP_C = 85.0
RESUME_TEMP_C = 75.0
MIN_MEM_GIB = 8.0
MAX_LOAD_PLUS_THREADS = 12.0
MAX_SWAP_GROWTH_GIB = 1.0
MIN_DISK_GIB = 20.0
MAX_THREADS_HARD = 6
MAX_BLOCK_SECONDS = 7200


def set_single_thread_blas():
    for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[var] = "1"


def read_mem_swap_gib():
    avail_kb = 0
    swap_tot_kb = 0
    swap_free_kb = 0
    with open("/proc/meminfo", "r") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                avail_kb = int(line.split()[1])
            elif line.startswith("SwapTotal:"):
                swap_tot_kb = int(line.split()[1])
            elif line.startswith("SwapFree:"):
                swap_free_kb = int(line.split()[1])
    avail_gib = avail_kb / (1024.0 * 1024.0)
    swap_used_gib = max(0, swap_tot_kb - swap_free_kb) / (1024.0 * 1024.0)
    return avail_gib, swap_used_gib


def read_cpu_temp_c():
    temps = []
    try:
        out = subprocess.check_output(["sensors"], stderr=subprocess.DEVNULL, text=True, timeout=5)
        for line in out.splitlines():
            if any(k in line for k in ("Package id", "Core ", "Tctl:", "Tdie:")):
                m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*°?C", line)
                if m:
                    v = float(m.group(1))
                    if 0.0 < v < 130.0:
                        temps.append(v)
    except Exception:
        pass
    if not temps:
        for z in range(16):
            p = f"/sys/class/thermal/thermal_zone{z}/temp"
            if os.path.exists(p):
                try:
                    v = int(open(p).read().strip()) / 1000.0
                    if 0.0 < v < 130.0:
                        temps.append(v)
                except Exception:
                    pass
    return max(temps) if temps else None


def read_disk_free_gib(path=DEFAULT_DISK_PATH):
    try:
        st = shutil.disk_usage(path)
        return st.free / (1024.0 ** 3)
    except Exception:
        return 0.0


class ResourceWatchdog:
    def __init__(
        self,
        log_dir,
        disk_path=DEFAULT_DISK_PATH,
        max_temp_stop_c=MAX_TEMP_STOP_C,
        resume_temp_c=RESUME_TEMP_C,
        max_threads_hard=MAX_THREADS_HARD,
        max_load_plus_threads=MAX_LOAD_PLUS_THREADS,
        thermal_drop_hits=3,
        thermal_drop_window_s=600,
    ):
        set_single_thread_blas()
        self.log_dir = log_dir
        self.disk_path = disk_path
        self.max_temp_stop_c = float(max_temp_stop_c)
        self.resume_temp_c = float(resume_temp_c)
        self.max_threads_hard = int(max_threads_hard)
        self.max_load_plus_threads = float(max_load_plus_threads)
        self.thermal_drop_hits = int(thermal_drop_hits)
        self.thermal_drop_window_s = float(thermal_drop_window_s)
        self._thermal_hit_times = []
        self.permanent_drop_event = threading.Event()
        os.makedirs(self.log_dir, exist_ok=True)
        day = datetime.datetime.now().strftime("%Y%m%d")
        self.log_path = os.path.join(self.log_dir, f"resources_{day}.tsv")
        if not os.path.exists(self.log_path):
            with open(self.log_path, "w") as fh:
                fh.write("time\tstep\tworkers\tload1\tmem_avail_gib\tswap_used_gib\tcpu_temp_c\tdisk_free_gib\taction\n")
        _, self.init_swap_gib = read_mem_swap_gib()
        self.pause_count = 0
        self.pause_reasons = {}
        self.min_mem_avail_gib = float("inf")
        self.throttle_event = threading.Event()
        self._lock = threading.Lock()
        self._stop_evt = threading.Event()
        self._bg_thread = None
        self._active_step = "idle"
        self._active_workers = 0
        self._worker_pids_fn = None

    def _note_thermal_hit(self):
        now = time.time()
        self._thermal_hit_times = [t for t in self._thermal_hit_times if now - t <= self.thermal_drop_window_s]
        self._thermal_hit_times.append(now)
        if len(self._thermal_hit_times) > self.thermal_drop_hits:
            self.permanent_drop_event.set()
            return True
        return False

    def _log_row(self, step, workers, load1, mem_gib, swap_gib, temp_c, disk_gib, action):
        if mem_gib < self.min_mem_avail_gib:
            self.min_mem_avail_gib = mem_gib
        ts = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        t_str = f"{temp_c:.1f}" if temp_c is not None else "NA"
        line = f"{ts}\t{step}\t{workers}\t{load1:.2f}\t{mem_gib:.2f}\t{swap_gib:.2f}\t{t_str}\t{disk_gib:.2f}\t{action}\n"
        with self._lock:
            with open(self.log_path, "a") as fh:
                fh.write(line)

    def _record_pause(self, reason):
        self.pause_count += 1
        self.pause_reasons[reason] = self.pause_reasons.get(reason, 0) + 1

    def check_and_wait(self, step, requested_workers=2, est_mem_per_worker_gib=1.5, need_disk_write=True, poll_s=60):
        t_start = time.time()
        last_swap = None
        while True:
            load1 = os.getloadavg()[0]
            mem_gib, swap_gib = read_mem_swap_gib()
            temp_c = read_cpu_temp_c()
            disk_gib = read_disk_free_gib(self.disk_path)

            max_w = min(self.max_threads_hard, requested_workers)
            if temp_c is None:
                max_w = min(max_w, 3)

            if est_mem_per_worker_gib > 0:
                ram_headroom = mem_gib - MIN_MEM_GIB
                ram_w = int(ram_headroom // est_mem_per_worker_gib) if ram_headroom >= 0 else 0
            else:
                ram_w = max_w if mem_gib >= MIN_MEM_GIB else 0

            load_w = int(self.max_load_plus_threads - load1)
            eff_w = min(max_w, ram_w, load_w)

            reasons = []
            if temp_c is not None and temp_c >= self.max_temp_stop_c:
                reasons.append(f"temp={temp_c:.1f}C>={self.max_temp_stop_c:.0f}C")
            if mem_gib < MIN_MEM_GIB or ram_w < 1:
                reasons.append(f"mem={mem_gib:.2f}GiB<8GiB")
            if load1 + 1 > self.max_load_plus_threads or load_w < 1:
                reasons.append(f"load={load1:.2f}+1>{self.max_load_plus_threads:.0f}")
            swap_growth = swap_gib - self.init_swap_gib
            if swap_growth > MAX_SWAP_GROWTH_GIB and (last_swap is None or swap_gib > last_swap + 0.02):
                reasons.append(f"swap_growth={swap_growth:.2f}GiB>1GiB")
            if need_disk_write and disk_gib < MIN_DISK_GIB:
                reasons.append(f"disk={disk_gib:.2f}GiB<20GiB")
            last_swap = swap_gib

            if not reasons and eff_w >= 1:
                action = "OK" if eff_w == requested_workers else f"REDUCE_WORKERS({requested_workers}->{eff_w})"
                self._log_row(step, eff_w, load1, mem_gib, swap_gib, temp_c, disk_gib, action)
                return eff_w

            r_str = ";".join(reasons)
            self._record_pause(r_str)
            self._log_row(step, 0, load1, mem_gib, swap_gib, temp_c, disk_gib, f"PAUSE({r_str})")
            print(f"[watchdog] PAUSE {step}: {r_str} (polling in {poll_s}s)", flush=True)
            if time.time() - t_start > MAX_BLOCK_SECONDS:
                self._log_row(step, 0, load1, mem_gib, swap_gib, temp_c, disk_gib, "BLOCKED_2H_TIMEOUT")
                raise RuntimeError(f"Watchdog blocked >2h on {step}: {r_str}")
            time.sleep(poll_s)

    def start_monitor(self, step, workers, worker_pids_fn=None, interval_s=60):
        self.stop_monitor()
        self._active_step = step
        self._active_workers = workers
        self._worker_pids_fn = worker_pids_fn
        self._stop_evt.clear()

        def _loop():
            suspended = False
            last_swap = self.init_swap_gib
            while not self._stop_evt.wait(interval_s):
                load1 = os.getloadavg()[0]
                mem_gib, swap_gib = read_mem_swap_gib()
                temp_c = read_cpu_temp_c()
                disk_gib = read_disk_free_gib(self.disk_path)
                action = "MONITOR_OK"
                pids = self._worker_pids_fn() if self._worker_pids_fn else []
                if temp_c is not None and temp_c >= self.max_temp_stop_c and not suspended:
                    for pid in pids:
                        try:
                            os.kill(pid, signal.SIGSTOP)
                        except OSError:
                            pass
                    suspended = True
                    drop_now = self._note_thermal_hit()
                    if drop_now:
                        self.throttle_event.set()
                    self._record_pause(f"thermal_sigstop_{temp_c:.1f}C")
                    action = f"SIGSTOP_THERMAL({temp_c:.1f}C,n={len(pids)}{',DROP_WORKER' if drop_now else ''})"
                    print(f"[watchdog] {action}", flush=True)
                elif suspended:
                    if temp_c is not None and temp_c <= self.resume_temp_c:
                        for pid in pids:
                            try:
                                os.kill(pid, signal.SIGCONT)
                            except OSError:
                                pass
                        suspended = False
                        action = f"SIGCONT_THERMAL({temp_c:.1f}C,n={len(pids)})"
                        print(f"[watchdog] {action}", flush=True)
                    else:
                        action = f"WAITING_COOL({temp_c:.1f}C)" if temp_c is not None else "WAITING_COOL"
                elif mem_gib < MIN_MEM_GIB:
                    self.throttle_event.set()
                    self._record_pause(f"low_mem_runtime_{mem_gib:.2f}GiB")
                    action = f"LOW_MEM_THROTTLE(mem={mem_gib:.2f}GiB<8GiB)"
                    print(f"[watchdog] {action}", flush=True)
                elif (swap_gib - self.init_swap_gib) > MAX_SWAP_GROWTH_GIB and swap_gib > last_swap + 0.02:
                    self.throttle_event.set()
                    self._record_pause(f"swap_growth_runtime_{swap_gib - self.init_swap_gib:.2f}GiB")
                    action = f"SWAP_THROTTLE(swap={swap_gib:.2f}GiB)"
                    print(f"[watchdog] {action}", flush=True)
                last_swap = swap_gib
                self._log_row(self._active_step, self._active_workers, load1, mem_gib, swap_gib, temp_c, disk_gib, action)

        self._bg_thread = threading.Thread(target=_loop, daemon=True)
        self._bg_thread.start()

    def stop_monitor(self):
        if self._bg_thread is not None:
            self._stop_evt.set()
            self._bg_thread.join(timeout=2)
            self._bg_thread = None

    def needs_throttle(self):
        if self.throttle_event.is_set() or self.permanent_drop_event.is_set():
            return True
        mem_gib, swap_gib = read_mem_swap_gib()
        if mem_gib < MIN_MEM_GIB:
            return True
        if (swap_gib - self.init_swap_gib) > MAX_SWAP_GROWTH_GIB:
            return True
        temp_c = read_cpu_temp_c()
        if temp_c is not None and temp_c >= self.max_temp_stop_c:
            return True
        return False


def make_v08_watchdog(log_dir, disk_path=DEFAULT_DISK_PATH):
    """Dedicated-workstation v0.8 feasibility watchdog (8 threads, load<=14, 90C/80C, >3 hits/10m -> drop worker)."""
    return ResourceWatchdog(
        log_dir=log_dir,
        disk_path=disk_path,
        max_temp_stop_c=90.0,
        resume_temp_c=80.0,
        max_threads_hard=8,
        max_load_plus_threads=14.0,
        thermal_drop_hits=3,
        thermal_drop_window_s=600.0,
    )


def run_bounded_pool(fn, tasks, step, requested_workers=2, est_mem_per_worker_gib=2.0, on_result=None, watchdog=None, need_disk_write=False):
    """
    Execute `fn` over `tasks` with dynamic bounded-inflight submission.
    If MemAvailable falls below 8.0 GiB (or swap grows >1 GiB or CPU hits thermal-drop cap) while running,
    stops launching new tasks, drains running workers, reduces max_inflight, waits until safe,
    and resumes with fewer concurrent workers.
    """
    if not tasks:
        return []
    max_hard = watchdog.max_threads_hard if watchdog is not None else MAX_THREADS_HARD
    eff_w = min(max_hard, max(1, int(requested_workers)))
    if watchdog is not None:
        watchdog.permanent_drop_event.clear()
        watchdog._thermal_hit_times = []
        eff_w = watchdog.check_and_wait(step, requested_workers=eff_w, est_mem_per_worker_gib=est_mem_per_worker_gib, need_disk_write=need_disk_write)
    results = []
    if eff_w == 1 or len(tasks) == 1:
        for t in tasks:
            if watchdog is not None:
                watchdog.check_and_wait(step, requested_workers=1, est_mem_per_worker_gib=est_mem_per_worker_gib, need_disk_write=need_disk_write)
            res = fn(t)
            if on_result is not None:
                on_result(res)
            else:
                results.append(res)
        return results

    idx = 0
    n_tasks = len(tasks)
    cur_limit = eff_w
    while idx < n_tasks:
        if watchdog is not None:
            watchdog.throttle_event.clear()
        with concurrent.futures.ProcessPoolExecutor(max_workers=cur_limit) as ex:
            if watchdog is not None:
                watchdog.start_monitor(step, cur_limit, lambda: [p.pid for p in ex._processes.values()] if ex._processes else [])
            try:
                inflight = set()
                throttled = False
                while idx < n_tasks or inflight:
                    if not throttled:
                        while idx < n_tasks and len(inflight) < cur_limit:
                            if watchdog is not None and watchdog.needs_throttle():
                                throttled = True
                                break
                            inflight.add(ex.submit(fn, tasks[idx]))
                            idx += 1
                    if not inflight:
                        break
                    done, inflight = concurrent.futures.wait(inflight, return_when=concurrent.futures.FIRST_COMPLETED)
                    for fut in done:
                        res = fut.result()
                        if on_result is not None:
                            on_result(res)
                        else:
                            results.append(res)
                    if watchdog is not None and watchdog.needs_throttle() and not throttled:
                        throttled = True
            finally:
                if watchdog is not None:
                    watchdog.stop_monitor()
        if idx < n_tasks:
            cur_limit = max(1, cur_limit - 1)
            if watchdog is not None:
                new_w = watchdog.check_and_wait(f"{step}_resume", requested_workers=cur_limit, est_mem_per_worker_gib=est_mem_per_worker_gib, need_disk_write=need_disk_write)
                cur_limit = min(cur_limit, new_w)
            print(f"[watchdog] Resuming {step} at task {idx}/{n_tasks} with workers={cur_limit}", flush=True)
    return results


def atomic_write_tsv(df, out_path):
    tmp_path = out_path + ".tmp"
    df.to_csv(tmp_path, sep="\t", index=False)
    os.replace(tmp_path, out_path)


def atomic_write_json(obj, out_path):
    import json
    tmp_path = out_path + ".tmp"
    with open(tmp_path, "w") as fh:
        json.dump(obj, fh, indent=2, sort_keys=True)
    os.replace(tmp_path, out_path)
