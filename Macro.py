import os
import subprocess
import tempfile
import shutil
from pathlib import Path
import numpy as np
from scipy.optimize import differential_evolution
import time

#!/usr/bin/env python3
"""
Macro.py

- Edits h_shape_tampered.lua to set geometry parameters
- Calls FEMM (via wine) to run the Lua script
- Loads FEMM output (CSV) and computes metrics:
    * maximize mean flux in yoke (heuristic: mean |B_x|)
    * constraints: max |B| <= 1.45 (hard constraint via penalty)
    * field quality: delta_B_B0 = log10(abs(B_x - B_x[0]) / B_x[0]) must be < -3 (penalized)
- Simple global optimization using differential_evolution.

Adjust paths, file-names and bounds to match your setup.
"""


# --- USER CONFIG: edit if needed ---
FEMM_EXE = os.path.expanduser("~/.wine/c_drive/femm42/bin/femm.exe")
TEMPLATE_LUA = Path("h_shape_tampered.lua")                # original lua template (must exist)
WORKING_LUA = Path("h_shape_tampered_run.lua")            # generated lua that will be run
# FEMM run will produce at least one CSV output file. If your Lua writes a specific filename,
# set OUTPUT_CSV to that name. Otherwise the code will pick the newest .csv after the run.
OUTPUT_CSV = None  # e.g. "femm_Bprofile.csv" or None to auto-detect
# Parameter bounds: [min, max]
BOUNDS = [
    (0.0, 0.3),   # dent_pole_h (fraction of pole width/height)
    (0.0, 0.3),   # dent_pole_w
    (0.0, 1.0),   # dl_int
    (0.0, 1.0),   # dl_ext
]
# Penalty weights (tune as needed)
PENALTY_MAX_B = 1e6
PENALTY_DELTA_B = 1e4
# required field-quality threshold
DELTA_B_THRESHOLD = -3.0
# maximum allowed flux density (Tesla)
MAX_B_ALLOWED = 1.45

# --- helpers ---
def replace_params_in_lua(template_path: Path, out_path: Path, params):
    """
    Replace lines starting with:
      local dent_pole_h = ...
      local dent_pole_w = ...
      local dl_int = ...
      local dl_ext = ...
    with the numeric values from params tuple/list in same order.
    """
    names = ["dent_pole_h", "dent_pole_w", "dl_int", "dl_ext"]
    vals = list(params)
    txt = template_path.read_text()
    lines = txt.splitlines()
    out_lines = []
    for ln in lines:
        stripped = ln.strip()
        replaced = False
        for name, v in zip(names, vals):
            if stripped.startswith(f"local {name} " ) or stripped.startswith(f"local {name}="):
                # preserve indentation
                indent = ln[: ln.find("l")] if "l" in ln else ""
                out_lines.append(f"{indent}local {name} = {v}")
                replaced = True
                break
        if not replaced:
            out_lines.append(ln)
    out_path.write_text("\n".join(out_lines))
    return out_path

def run_femm(lua_path: Path, femm_exe=FEMM_EXE, timeout=60):
    cmd = ["wine", femm_exe, "-lua", str(lua_path)]
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(f"FEMM failed: returncode {proc.returncode}\nstdout:\n{proc.stdout.decode()}\nstderr:\n{proc.stderr.decode()}")
    return proc

def pick_latest_csv(after_time=None, timeout=30.0):
    """
    Pick newest csv in cwd (or given output filename). If no file is immediately
    available (common when FEMM/Wine is still flushing files), poll up to
    `timeout` seconds before giving up.
    """
    end_time = time.time() + timeout
    if OUTPUT_CSV:
        p = Path(OUTPUT_CSV)
        # Wait until explicit output file exists (or timeout)
        while True:
            if p.exists():
                return p
            if time.time() > end_time:
                raise FileNotFoundError(f"Expected output CSV {OUTPUT_CSV} not found after {timeout}s")
            time.sleep(0.25)

    # Otherwise poll for any new .csv created after `after_time` (if provided)
    while True:
        files = list(Path(".").glob("*.csv"))
        if files:
            if after_time:
                recent = [f for f in files if f.stat().st_mtime >= (after_time - 0.5)]
                if recent:
                    recent.sort(key=lambda p: p.stat().st_mtime, reverse=True)
                    return recent[0]
            else:
                files.sort(key=lambda p: p.stat().st_mtime, reverse=True)
                return files[0]

        if time.time() > end_time:
            raise FileNotFoundError(f"No CSV outputs found in current directory after FEMM run (waited {timeout}s)")
        time.sleep(0.25)

def read_profile(csv_path: Path):
    """
    Expect CSV with two columns: x (mm), B_x (T) (or at least B_x present).
    If file has header, numpy.genfromtxt will handle it.
    """
    data = np.genfromtxt(csv_path, delimiter=",")
    if data.ndim == 1 and data.size >= 2:
        x = np.array([data[0]])
        Bx = np.array([data[1]])
    else:
        if data.shape[1] < 2:
            raise ValueError("CSV must contain at least two columns (x, B_x)")
        x = data[:, 0]
        Bx = data[:, 1]
    return {"x": x, "B_x": Bx}

def evaluate_candidate(params):
    """
    Runs FEMM for the given parameter vector and returns an objective value (to minimize).
    Objective = -mean(|B| in yoke) + penalties for violations.
    Lower objective is better.
    """
    # create modified lua
    replace_params_in_lua(TEMPLATE_LUA, WORKING_LUA, params)
    t0 = time.time()
    # run FEMM
    try:
        run_femm(WORKING_LUA)
    except Exception as e:
        # heavy penalty if FEMM fails
        print("FEMM run failed:", e)
        return 1e9

    # find output CSV (most recent)
    try:
        csvp = pick_latest_csv(after_time=t0)
    except Exception as e:
        print("Could not find output CSV:", e)
        return 1e9

    data = read_profile(csvp)
    x = data["x"]
    Bx = data["B_x"]
    # metric: mean absolute B inside yoke (heuristic: assume entire profile is along the yoke)
    mean_abs_B = float(np.mean(np.abs(Bx)))
    # max magnitude
    max_B = float(np.max(np.abs(Bx)))
    # delta_B_B0 as user requested
    B0 = Bx[0] if Bx.size > 0 else 1.0
    # avoid divide-by-zero
    if np.isclose(B0, 0.0):
        delta = np.full_like(Bx, -np.inf)
    else:
        delta = np.log10(np.abs(Bx - B0) / np.abs(B0) + 1e-300)

    # fraction of points violating field-quality threshold
    viol_frac = float(np.mean(delta >= DELTA_B_THRESHOLD))

    # build objective: we want to maximize mean_abs_B but keep max_B <= MAX_B_ALLOWED and viol_frac == 0
    obj = -mean_abs_B
    if max_B > MAX_B_ALLOWED:
        obj += PENALTY_MAX_B * (max_B - MAX_B_ALLOWED)
    if viol_frac > 0:
        obj += PENALTY_DELTA_B * viol_frac

    # small info
    print(f"params={params} mean|B|={mean_abs_B:.6f} max|B|={max_B:.6f} viol_frac={viol_frac:.4f} obj={obj:.6g}")
    return obj

def optimize():
    res = differential_evolution(evaluate_candidate, BOUNDS, maxiter=40, popsize=12, polish=True, disp=True, seed=1234)
    print("Optimization finished. best x:", res.x, "best fun:", res.fun)
    # write final lua with best params
    replace_params_in_lua(TEMPLATE_LUA, Path("h_shape_tampered_best.lua"), res.x)
    print("Best Lua written to h_shape_tampered_best.lua")
    return res

if __name__ == "__main__":
    # quick checks
    if not Path(FEMM_EXE).exists():
        raise FileNotFoundError(f"FEMM exe not found at {FEMM_EXE}. Edit FEMM_EXE at top of this file.")
    if not TEMPLATE_LUA.exists():
        raise FileNotFoundError(f"Template Lua not found at {TEMPLATE_LUA}. Place your h_shape_tampered.lua in the same folder or edit TEMPLATE_LUA.")
    # run optimizer
    res = optimize()
    print("Done.")