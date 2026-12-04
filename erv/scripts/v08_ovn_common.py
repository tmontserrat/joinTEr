#!/usr/bin/env python3
"""
Shared helpers for TEjoiner-ERV v0.8 overnight study (branch v08-overnight).

Re-exports frozen helpers from scripts/v08_feas_common.py (single source of truth)
and provides the v0.8-overnight watchdog (nproc-2 threads, 4 DP workers max subject to
MemAvailable - workers*(peak*1.25) >= 8 GiB, clean drop-1-worker on swap_growth > 1 GiB
instead of infinite pause-resume).
"""

import os
import sys
import time
import concurrent.futures

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(V05_DIR))
if os.path.join(V05_DIR, "scripts") not in sys.path:
    sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

import v08_feas_common as v8c
from watchdog import (
    ResourceWatchdog,
    read_mem_swap_gib,
    read_cpu_temp_c,
    read_disk_free_gib,
    set_single_thread_blas,
    atomic_write_json,
    atomic_write_tsv,
    MIN_MEM_GIB,
    MAX_SWAP_GROWTH_GIB,
    DEFAULT_DISK_PATH,
)

# Re-export frozen helpers
rec03 = v8c.rec03
DEV_CHROMS_H39 = v8c.DEV_CHROMS_H39
HALF_A_H39 = v8c.HALF_A_H39
HALF_B_H39 = v8c.HALF_B_H39
MM39_CHROMS = v8c.MM39_CHROMS
HALF_A_MM = v8c.HALF_A_MM
HALF_B_MM = v8c.HALF_B_MM
HFA = v8c.HFA
MFA = v8c.MFA
SEGDUP_H39 = v8c.SEGDUP_H39
CLASS_MAP = v8c.CLASS_MAP

build_fam_counts = v8c.build_fam_counts
load_fdr_lookup = v8c.load_fdr_lookup
build_ev_lite = v8c.build_ev_lite
load_v071_baseline = v8c.load_v071_baseline
support_category = v8c.support_category
eval_outer_tsd_elements = v8c.eval_outer_tsd_elements
eval_outer_tsd_matched_unchanged = v8c.eval_outer_tsd_matched_unchanged

NPROC = os.cpu_count() or 8
MAX_THREADS_OVN = max(1, NPROC - 2)
DP_MEASURED_PEAK_GIB = 6.0
DP_EST_MEM_PER_WORKER_GIB = DP_MEASURED_PEAK_GIB * 1.25  # 7.5 GiB


def make_v08_ovn_watchdog(log_dir=None, disk_path=DEFAULT_DISK_PATH):
    """Overnight watchdog: <= nproc-2 threads, 90C/80C, >3 thermal hits/10m -> drop worker."""
    ld = log_dir or os.path.join(V05_DIR, "logs")
    return ResourceWatchdog(
        log_dir=ld,
        disk_path=disk_path,
        max_temp_stop_c=90.0,
        resume_temp_c=80.0,
        max_threads_hard=MAX_THREADS_OVN,
        max_load_plus_threads=float(MAX_THREADS_OVN + 4),
        thermal_drop_hits=3,
        thermal_drop_window_s=600.0,
    )


def compute_safe_dp_workers(requested=4, peak_gib=DP_MEASURED_PEAK_GIB):
    """Compute DP workers satisfying MemAvailable - w*(peak*1.25) >= 8 GiB, capped at 4."""
    mem_gib, swap_gib = read_mem_swap_gib()
    per_w = peak_gib * 1.25
    headroom = mem_gib - MIN_MEM_GIB
    w_ram = int(headroom // per_w) if headroom > 0 else 1
    w = max(1, min(4, int(requested), w_ram, MAX_THREADS_OVN))
    return w, round(mem_gib, 2), round(swap_gib, 2)


def run_ovn_bounded_pool(
    fn, tasks, step, requested_workers=3, est_mem_per_worker_gib=DP_EST_MEM_PER_WORKER_GIB,
    on_result=None, watchdog=None, need_disk_write=True,
):
    """
    Execute `fn` over `tasks` with overnight swap-drop rule:
      - If swap grows > 1 GiB above baseline while running, cleanly drop 1 worker at a chunk boundary,
        re-baseline init_swap_gib so we do NOT spin in infinite pause-resume, and continue with fewer workers.
      - Respects MemAvailable >= 8 GiB, CPU <= 90C (SIGSTOP/SIGCONT), Disk >= 20 GiB.
    """
    if not tasks:
        return []
    if watchdog is None:
        watchdog = make_v08_ovn_watchdog()
    watchdog.permanent_drop_event.clear()
    watchdog._thermal_hit_times = []
    _, watchdog.init_swap_gib = read_mem_swap_gib()
    eff_w = watchdog.check_and_wait(
        step, requested_workers=min(requested_workers, MAX_THREADS_OVN),
        est_mem_per_worker_gib=est_mem_per_worker_gib, need_disk_write=need_disk_write,
    )
    results = []
    if eff_w == 1 or len(tasks) == 1:
        for t in tasks:
            mem_g, sw_g = read_mem_swap_gib()
            if (sw_g - watchdog.init_swap_gib) > MAX_SWAP_GROWTH_GIB:
                watchdog.init_swap_gib = sw_g
            watchdog.check_and_wait(step, requested_workers=1, est_mem_per_worker_gib=0.0, need_disk_write=need_disk_write)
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
        watchdog.throttle_event.clear()
        with concurrent.futures.ProcessPoolExecutor(max_workers=cur_limit) as ex:
            watchdog.start_monitor(step, cur_limit, lambda: [p.pid for p in ex._processes.values()] if ex._processes else [])
            try:
                inflight = set()
                throttled = False
                while idx < n_tasks or inflight:
                    if not throttled:
                        while idx < n_tasks and len(inflight) < cur_limit:
                            if watchdog.needs_throttle():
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
                    if watchdog.needs_throttle() and not throttled:
                        throttled = True
            finally:
                watchdog.stop_monitor()
        if idx < n_tasks:
            cur_limit = max(1, cur_limit - 1)
            _, sw_now = read_mem_swap_gib()
            if (sw_now - watchdog.init_swap_gib) > MAX_SWAP_GROWTH_GIB:
                # Re-baseline swap after dropping 1 worker per overnight rule (do not loop pause-resume)
                watchdog.init_swap_gib = sw_now
            new_w = watchdog.check_and_wait(
                f"{step}_drop", requested_workers=cur_limit,
                est_mem_per_worker_gib=(est_mem_per_worker_gib if cur_limit > 1 else 0.0),
                need_disk_write=need_disk_write,
            )
            cur_limit = max(1, min(cur_limit, new_w))
            print(f"[ovn-watchdog] Dropped to workers={cur_limit} at task {idx}/{n_tasks} (swap={sw_now:.2f}GiB)", flush=True)
    return results
