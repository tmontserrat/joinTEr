"""Run a process group with the authorized CPU and RAM budget."""
import argparse
import os
import signal
import subprocess
import sys
import time
from pathlib import Path
PILOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(PILOT))
from guard import metrics

def run(argv,workers):
    child=None
    paused=False
    last=None
    try:
        while child is None or child.poll() is None:
            load,ram,cpu=metrics()
            ready=load+workers<=12 and ram>=8 and cpu<(80 if child and not paused else 78)
            if ready!=last:
                print(time.strftime("%FT%TZ",time.gmtime()),"run" if ready else "wait",
                      f"load={load:.2f} workers={workers} available={ram:.2f}GiB CPU={cpu:.1f}C",
                      flush=True)
                last=ready
            if ready and child is None:
                env={**os.environ,"PYTHONDONTWRITEBYTECODE":"1"}
                for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
                    env[k]="1"
                child=subprocess.Popen(["nice","-n","15","ionice","-c","3",*argv],
                                       env=env,start_new_session=True)
            elif ready and paused:
                os.killpg(child.pid,signal.SIGCONT)
                paused=False
            elif not ready and child and not paused:
                os.killpg(child.pid,signal.SIGSTOP)
                paused=True
            time.sleep(2 if ready else 8)
    finally:
        if child and child.poll() is None:
            os.killpg(child.pid,signal.SIGKILL)
            child.wait()
    return child.returncode

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--workers",type=int,choices=range(1,7),default=4)
    p.add_argument("command",nargs=argparse.REMAINDER)
    a=p.parse_args()
    sys.exit(run(a.command,a.workers))
