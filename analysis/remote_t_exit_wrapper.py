"""Install the remote worker's small Python dependency and run one T exit."""

from __future__ import annotations

import subprocess
import sys
import runpy
import site
import shutil
import os
import threading
import time
from pathlib import Path


def heartbeat() -> None:
    progress = os.environ.get("RMQ_PROGRESS_FILE")
    if not progress:
        return
    path = Path(progress)
    while True:
        path.write_text(
            f"T exit wrapper alive {time.time():.3f}\n",
            encoding="utf-8",
        )
        time.sleep(30)


def main() -> int:
    threading.Thread(target=heartbeat, daemon=True).start()
    subprocess.check_call(
        [sys.executable, "-m", "pip", "install", "--user", "numpy", "scipy"],
    )
    user_site = site.getusersitepackages()
    site.addsitedir(user_site)
    backend = Path("analysis/site_frontier_v2_pair_remote.exe")
    shutil.copyfile("analysis/site_frontier_v2_pair.bin", backend)
    sys.argv = [
        "analysis/site_induced_exit.py",
        "T",
        "--exit",
        "9",
        "-9",
        "17",
        "--p",
        "4077/10000",
        "--q",
        "433/400",
        "--factors",
        "130",
        "115",
        "85",
        "70",
        "--last-contact",
        "--pair-masses",
        "--cliques",
        "--max-states",
        "2100000000",
        "--backend",
        str(backend),
        "--out",
        "results/followup_a100/plane_new/site_exit_T_p4077_q10825_r9_pair.json",
    ]
    runpy.run_path("analysis/site_induced_exit.py", run_name="__main__")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
