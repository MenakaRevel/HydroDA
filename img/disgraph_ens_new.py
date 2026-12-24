#!/opt/local/bin/python
# -*- coding: utf-8 -*-

import os
import sys
import ctypes
import datetime
import warnings
from multiprocessing import Pool, sharedctypes

import numpy as np
import pandas as pd
from numpy import ma
import matplotlib
matplotlib.use("Agg")  # Non-interactive backend for faster, safer multiprocessing
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

#===============================================================================
# Experiment setup
#===============================================================================
experiment = "ANO_WSE_ERA5_SWOT_Q0"
assim_out = f"/storage/revelnil/HydroDA/out/{experiment}"
print(assim_out)

sys.path.append("../etc/")
sys.path.append(assim_out)
import params as pm
import read_grdc as grdc
import read_hydat as hdat

#===============================================================================
# Optimized Stat Functions (Vectorized, no masked-array overhead)
#===============================================================================
def _valid_pair(s, o):
    """Return 1D arrays where both s and o are finite and o > 0."""
    s = np.asarray(s, dtype=np.float64).ravel()
    o = np.asarray(o, dtype=np.float64).ravel()
    mask = np.isfinite(s) & np.isfinite(o) & (o > 0.0)
    return s[mask], o[mask]

def NS(s, o):
    s, o = _valid_pair(s, o)
    if s.size == 0:
        return np.nan
    denom = np.sum((o - np.mean(o)) ** 2) + 1e-20
    return 1.0 - np.sum((s - o) ** 2) / denom

def KGE(s, o):
    s, o = _valid_pair(s, o)
    if s.size < 2:
        return np.nan
    mean_s, mean_o = np.mean(s), np.mean(o)
    B = mean_s / mean_o
    y = (np.std(s) / mean_s) / (np.std(o) / mean_o)
    r = np.corrcoef(o, s)[0, 1]
    return 1.0 - np.sqrt((r - 1.0) ** 2 + (B - 1.0) ** 2 + (y - 1.0) ** 2)

def correlation(s, o):
    s, o = _valid_pair(s, o)
    return 0.0 if s.size < 2 else np.corrcoef(o, s)[0, 1]

def RMSE(s, o):
    s, o = _valid_pair(s, o)
    return np.nan if s.size == 0 else np.sqrt(np.mean((s - o) ** 2))

import pandas as pd

def get_largest_gauge_per_river(csv_file, alloc_file):

    df = pd.read_csv(csv_file)

    # Read available gauge IDs from allocation file
    alloc = pd.read_csv(alloc_file, sep=r'\s+')

    # Convert IDs to numeric
    df['ID'] = pd.to_numeric(df['ID'], errors='coerce')
    alloc['ID'] = pd.to_numeric(alloc['ID'], errors='coerce')

    # Exclude invalid drainage areas
    df = df[df['area_ori'] > 0]

    # Keep only gauges available in alloc_file
    df = df[df['ID'].isin(alloc['ID'])]

    # Find largest gauge for each river
    idx = df.groupby('River Name')['area_ori'].idxmax()

    result = df.loc[idx].sort_values('River Name').reset_index(drop=True)

    return result

def get_id_station_river(river, df):
    sub = df[df['River Name'].str.contains(river, case=False, na=False)]

    if sub.empty:
        return None, None, None, None

    row = sub.loc[sub['area_ori'].idxmax()]

    return [str(row['ID'])], ["-".join(row['Station Name'].split())], [-99], [-99]
#===============================================================================
# Configuration & Metadata
#===============================================================================
os.makedirs(f"{assim_out}/figures/disgraph", exist_ok=True)

cama_map_dir = f"{pm.CaMa_dir()}/map/{pm.mapname()}"
with open(f"{cama_map_dir}/params.txt", "r") as f:
    lines = f.readlines()

nx = int(lines[0].split()[0])
ny = int(lines[1].split()[0])
gsize = float(lines[3].split()[0])

syear, smonth, sdate = 2023, 1, 1
eyear, emonth, edate = 2023, 12, 1
start_dt = datetime.date(syear, smonth, sdate)
end_dt = datetime.date(eyear, emonth, edate)

# +1 includes end_dt (Dec 31) so N matches inclusive GRDC date ranges
N = (end_dt - start_dt).days + 1
ens_mem = pm.ens_mem()
q_data = "redat" #"grdc"
ncpus = 40
# rivernames = ["AMAZON","MISSISSIPPI","MEKONG", "VOLGA", "COLORADO","MISSOURI","NIGER"]
rivernames = [
    "LENA", "NIGER", "CONGO", "OB", "MISSISSIPPI",
    "MEKONG", "AMAZON", "IRRAWADDY", "VOLGA", "YUKON",
    "DANUBE", "INDUS", "COLORADO", "MISSOURI", "CHURCHILL",
    "SAINT LAWRENCE", "OHIO", "CONNECTICUT",
    "LIARD", "MACKENZIE", "PEACE", "SLAVE", "ARCTIC RED"
]
print("days:", N)

#===============================================================================
# Pre-compute Station Metadata & Grid Indices ONCE
#===============================================================================
grdc_alloc_file = f"{cama_map_dir}/GRDC_alloc.txt"

# river names comes from
grdc_meta_file = f"{cama_map_dir}/../dat/GRDC_allocated.csv"
largest_gauges = get_largest_gauge_per_river(grdc_meta_file, grdc_alloc_file)

river, staid, pname = [], [], []
for rivername in rivernames:
    if q_data == "hydat":
        grdc_id, station_loc, _, _ = hdat.get_hydat_loc(rivername)
    elif q_data == "redat":
        grdc_id, station_loc, _, _ = get_id_station_river(rivername,largest_gauges)
        if grdc_id == None:
            print (f"No matching data for{rivername}")
            continue
    else:
        grdc_id, station_loc, _, _ = grdc.get_grdc_loc_v396(rivername, fname=grdc_alloc_file)
    # print (grdc_id, station_loc)
    river.extend([rivername] * len(station_loc))
    staid.extend(grdc_id)
    pname.extend(station_loc)

pnum = len(pname)
print("Total stations:", pnum)

ix1_arr = np.empty(pnum, dtype=np.int32)
iy1_arr = np.empty(pnum, dtype=np.int32)
ix2_arr = np.empty(pnum, dtype=np.int32)
iy2_arr = np.empty(pnum, dtype=np.int32)

for i, name in enumerate(staid):
    if q_data == "hydat":
        ix1, iy1, ix2, iy2 = hdat.get_hdat_station(name)
    else:
        ix1, iy1, ix2, iy2 = grdc.get_grdc_id_v396(name, fname=grdc_alloc_file)
        # if result is None:
        #     print(f"No matching GRDC ID: {name}")
        #     continue
    ix1_arr[i], iy1_arr[i], ix2_arr[i], iy2_arr[i] = ix1, iy1, ix2, iy2

has_second = (ix2_arr != -9999) & (iy2_arr != -9999)
iy2_valid = iy2_arr[has_second]
ix2_valid = ix2_arr[has_second]

#===============================================================================
# Shared Memory Allocation (Direct, no intermediate np.zeros copy)
#===============================================================================
shape = (N, ens_mem, pnum)
total_size = N * ens_mem * pnum

shared_opn_buf = sharedctypes.RawArray(ctypes.c_float, total_size)
shared_asm_buf = sharedctypes.RawArray(ctypes.c_float, total_size)

# Build task list: (dt_index, ens_index, date_str, num_str)
inputlist = []
for dt in range(N):
    target_dt = start_dt + datetime.timedelta(days=dt)
    date_str = target_dt.strftime("%Y%m%d")
    for num in range(ens_mem):
        inputlist.append((dt, num, date_str, f"{num + 1:03d}"))

#===============================================================================
# Parallel File Reading using np.memmap
#===============================================================================
def _extract_stations(fname):
    """Memory-map a binary grid and extract values for all target stations."""
    grid = np.memmap(fname, dtype=np.float32, mode="r", shape=(ny, nx))
    vals = grid[iy1_arr, ix1_arr].copy()
    if np.any(has_second):
        vals[has_second] += grid[iy2_valid, ix2_valid]
    return vals

def read_data(args):
    dt, num, date_str, numch = args

    tmp_opn = np.frombuffer(shared_opn_buf, dtype=np.float32).reshape(shape)
    tmp_asm = np.frombuffer(shared_asm_buf, dtype=np.float32).reshape(shape)

    fname_asm = f"{assim_out}/assim_out/outflw/assim/outflw{date_str}_{numch}.bin"
    # Swap fname_opn below whenever you want to read a separate open/other run
    fname_opn = fname_asm
    # fname_opn = f"{assim_out}/assim_out/outflw/open/outflw{date_str}_{numch}.bin"

    asm_vals = _extract_stations(fname_asm)
    tmp_asm[dt, num, :] = asm_vals

    if fname_opn == fname_asm:
        tmp_opn[dt, num, :] = asm_vals
    else:
        tmp_opn[dt, num, :] = _extract_stations(fname_opn)

#===============================================================================
# Parallel Figure Generation
#===============================================================================
x_days = np.arange(N)
obstype = pm.obs_name()
exptype = "virtual" if obstype == "vSWOT" else "real"

def make_fig(point):
    opn = np.frombuffer(shared_opn_buf, dtype=np.float32).reshape(shape)
    asm = np.frombuffer(shared_asm_buf, dtype=np.float32).reshape(shape)

    opn_pt = opn[:, :, point]
    asm_pt = asm[:, :, point]

    if exptype == "virtual":
        labels = ["true", "assimilated"]
        org = np.zeros(N, dtype=np.float32)
    else:
        if q_data == "hydat":
            org = np.asarray(hdat.hydat_dis(staid[point], 2024, 2024, emon=10, eday=31))
            labels = ["HYDAT", "assimilated"]
        else:
            org = np.asarray(
                grdc.grdc_dis(staid[point], syear, eyear, smon=smonth, emon=emonth, sday=sdate, eday=edate)
            )
            labels = ["GRDC", "assimilated"]

    # Ensure observed array length matches x_days
    org = org[:N]

    fig, ax1 = plt.subplots()

    # Observed line
    lines = [
        ax1.plot(x_days[:len(org)], ma.masked_less(org, 0.0), label=q_data, color="#34495e", linewidth=3.0, zorder=101)[0]
    ]

    # Vectorized ensemble plotting
    # ax1.plot(x_days, opn_pt, color="blue", linewidth=0.05, alpha=0.1, zorder=102)
    ax1.plot(x_days, asm_pt, color="red", linewidth=0.05, alpha=0.5, zorder=103)

    # Ensemble mean (uncomment opn_mean and add "simulated" to labels if plotting open separately)
    # opn_mean = np.mean(ma.masked_less(opn_pt, 0.0), axis=1)
    # lines.append(
    #     ax1.plot(x_days, opn_mean, label="simulated", color="#4dc7ec", linewidth=1.0, alpha=1.0, zorder=104)[0]
    # )

    asm_mean = np.mean(ma.masked_less(asm_pt, -1e19), axis=1)
    lines.append(
        ax1.plot(x_days, asm_mean, label="assimilated", color="#ff8021", linewidth=1.0, alpha=1.0, zorder=106)[0]
    )

    ax1.set_ylabel("discharge (m$^3$/s)", color="k")
    ax1.set_xlim(xmin=0, xmax=N)
    ax1.tick_params("y", colors="k")
    ax1.ticklabel_format(style="sci", axis="y", scilimits=(0, 0))
    ax1.yaxis.major.formatter._useMathText = True
    ax1.legend(lines, labels, ncol=1, loc="upper right")

    station_name = "".join(pname[point].replace("/", "").split())
    out_path = f"{assim_out}/figures/disgraph/{river[point]}-{station_name}.png"

    fig.savefig(out_path, dpi=500)
    plt.close(fig)
    return 0

#===============================================================================
# Main Execution
#===============================================================================
if __name__ == "__main__":
    with Pool(ncpus) as p:
        p.map(read_data, inputlist, chunksize=max(1, len(inputlist) // (ncpus * 4)))

    para_flag = 1
    if para_flag == 1:
        with Pool(ncpus) as p:
            p.map(make_fig, range(pnum))
    else:
        for pt in range(pnum):
            make_fig(pt)