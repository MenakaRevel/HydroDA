#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os, sys, ctypes, datetime, warnings, signal, time
from multiprocessing import Pool, sharedctypes
from importlib.metadata import version, PackageNotFoundError

import numpy as np
import pandas as pd
from numpy import ma

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

#===============================================================================
# RivRetrieve
#===============================================================================
try:
    import rivretrieve as rr
    RR_AVAILABLE = True

    try:
        RR_VERSION = version("rivretrieve")
    except PackageNotFoundError:
        RR_VERSION = "unknown"

    print("RivRetrieve:", RR_VERSION)

except Exception as e:
    rr, RR_AVAILABLE = None, False
    print("RivRetrieve import failed:", repr(e))

#===============================================================================
# Experiment setup
#===============================================================================
experiment = "ANO_WSE_ERA5_SWOT_Q0"
assim_out = f"/storage/revelnil/HydroDA/out/{experiment}"

print(assim_out)

sys.path.extend(["../etc/", assim_out])

import params as pm
import read_grdc as grdc
import read_hydat as hdat

#===============================================================================
# Configuration
#===============================================================================
syear, smonth, sdate = 2023, 1, 1
eyear, emonth, edate = 2024, 1, 1

start_dt = datetime.date(syear, smonth, sdate)
end_dt = datetime.date(eyear, emonth, edate)

N = (end_dt - start_dt).days + 1

ens_mem = pm.ens_mem()

q_data = "redat"        # redat / grdc / hydat
ncpus = 40

READ_OPEN = False

MAX_GAUGES_PER_RIVER = 5

# Provider timeout protection
FETCH_TIMEOUT = 3
CATALOG_TIMEOUT = 3

# Abort long retry sleeps
MAX_RETRY_SLEEP = 1

# Disable a provider after consecutive failures
MAX_PROVIDER_FAILS = 2

# IMPORTANT:
# Skip USGS completely for this run.
SKIP_PROVIDERS = {"usgs_nwis"}

#===============================================================================
# Rivers used only for GRDC and HYDAT modes
#===============================================================================
rivernames = [
    "LENA", "NIGER", "CONGO", "OB", "MISSISSIPPI", "MEKONG",
    "AMAZON", "IRRAWADDY", "VOLGA", "YUKON", "DANUBE", "INDUS",
    "COLORADO", "MISSOURI", "CHURCHILL", "SAINT LAWRENCE",
    "OHIO", "CONNECTICUT", "LIARD", "MACKENZIE", "PEACE",
    "SLAVE", "ARCTIC RED"
]

#===============================================================================
# Statistics
#===============================================================================
def _valid_pair(s, o):

    s = np.asarray(s, float).ravel()
    o = np.asarray(o, float).ravel()

    mask = np.isfinite(s) & np.isfinite(o) & (o > 0)

    return s[mask], o[mask]


def NS(s, o):

    s, o = _valid_pair(s, o)

    return (
        np.nan if s.size == 0
        else 1.0 - np.sum((s-o)**2) /
        (np.sum((o-o.mean())**2) + 1e-20)
    )


def KGE(s, o):

    s, o = _valid_pair(s, o)

    if s.size < 2 or s.mean() == 0 or o.mean() == 0:
        return np.nan

    B = s.mean() / o.mean()
    y = (s.std()/s.mean()) / (o.std()/o.mean())
    r = np.corrcoef(o, s)[0, 1]

    return 1.0 - np.sqrt(
        (r-1)**2 + (B-1)**2 + (y-1)**2
    )


def correlation(s, o):

    s, o = _valid_pair(s, o)

    return np.nan if s.size < 2 else np.corrcoef(o, s)[0, 1]


def RMSE(s, o):

    s, o = _valid_pair(s, o)

    return np.nan if s.size == 0 else np.sqrt(np.mean((s-o)**2))


#===============================================================================
# Read allocated gauges and metadata
#===============================================================================
def read_allocated_gauges(meta_file, alloc_file):

    meta = pd.read_csv(meta_file, dtype={"id": str})
    alloc = pd.read_csv(alloc_file, sep=r"\s+", dtype={"ID": str})

    meta["id"] = meta["id"].astype(str).str.strip()
    alloc["ID"] = alloc["ID"].astype(str).str.strip()

    df = meta.merge(
        alloc,
        left_on="id",
        right_on="ID",
        how="inner"
    )

    if df.empty:
        raise RuntimeError(
            "No matching station IDs between metadata and allocation files."
        )

    numeric_cols = [
        "lat", "lon", "area", "area_Input", "area_CaMa",
        "ix1", "iy1", "ix2", "iy2"
    ]

    for col in numeric_cols:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    #---------------------------------------------------------------------------
    # River-name fallback
    #---------------------------------------------------------------------------
    df["river_name"] = (
        df["river"].fillna("").astype(str).str.strip()
    )

    empty_river = df["river_name"] == ""

    station_name = (
        df.loc[empty_river, "station"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    # First attempt: split at -AT-
    df.loc[empty_river, "river_name"] = (
        station_name.str.split("-AT-").str[0]
    )

    # Second attempt: handle names without -AT-
    no_at = (
        empty_river &
        ~df["station"].fillna("").astype(str).str.contains(
            "-AT-", regex=False
        )
    )

    station_no_at = (
        df.loc[no_at, "station"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    df.loc[no_at, "river_name"] = station_no_at.where(
        ~station_no_at.str.contains("-RIVER-", regex=False),
        station_no_at.str.split("-RIVER-").str[0] + "-RIVER"
    )

    df["river_name"] = (
        df["river_name"].fillna("").astype(str).str.strip()
    )

    df.loc[df["river_name"] == "", "river_name"] = "RIVER"

    df["provider"] = (
        df["provider"].fillna("").astype(str).str.strip()
    )

    df["station"] = (
        df["station"].fillna("").astype(str).str.strip()
    )

    #---------------------------------------------------------------------------
    # Valid allocated gauges
    #---------------------------------------------------------------------------
    valid = (
        (df["area_CaMa"] > 0) &
        (df["ix1"] > 0) &
        (df["iy1"] > 0)
    )

    df = df.loc[valid].copy()

    if df.empty:
        raise RuntimeError("No valid allocated gauges.")

    # Missing second grid cell represented by -999
    for col in ["ix1", "iy1", "ix2", "iy2"]:
        df[col] = df[col].fillna(-999).astype(np.int32)

    return df.reset_index(drop=True)


#===============================================================================
# Metadata and allocation files
#===============================================================================
os.makedirs(
    f"{assim_out}/figures/disgraph",
    exist_ok=True
)

cama_map_dir = f"{pm.CaMa_dir()}/map/{pm.mapname()}"

with open(f"{cama_map_dir}/params.txt") as f:
    lines = f.readlines()

nx = int(lines[0].split()[0])
ny = int(lines[1].split()[0])
gsize = float(lines[3].split()[0])

grdc_alloc_file = f"{cama_map_dir}/rivretrieve_alloc.txt"

grdc_meta_file = (
    "/storage/revelnil/RivRetrieve/dat/rivretrieve_list.csv"
)

all_gauges = read_allocated_gauges(
    grdc_meta_file,
    grdc_alloc_file
)

print("\nTotal allocated gauges:", len(all_gauges))

print(
    "Total rivers in metadata:",
    all_gauges["river_name"].nunique()
)

print("\nProviders in allocated inventory:")
print(
    all_gauges["provider"]
    .value_counts(dropna=False)
    .to_string()
)

print("\nProviders skipped:", SKIP_PROVIDERS)

# Largest allocated gauge per river
largest_gauges = (
    all_gauges.sort_values(
        "area_CaMa",
        ascending=False
    )
    .groupby("river_name", sort=True)
    .head(1)
    .sort_values("river_name")
    .reset_index(drop=True)
)

print("\nLargest allocated gauge per river:")

print(
    largest_gauges[
        ["river_name", "id", "provider", "station", "area_CaMa"]
    ].to_string(index=False)
)

#===============================================================================
# RivRetrieve observation retrieval
#===============================================================================
rr_obs = {}

provider_catalog = {}
provider_fails = {}

disabled_providers = set(SKIP_PROVIDERS)

print("\nInitially disabled providers:", disabled_providers)


class FetchTimeout(BaseException):
    pass


class RateLimitAbort(BaseException):
    pass


def _timeout_handler(signum, frame):
    raise FetchTimeout("Operation timed out")


signal.signal(signal.SIGALRM, _timeout_handler)

_real_sleep = time.sleep


def _fast_fail_sleep(secs):

    if secs > MAX_RETRY_SLEEP:
        raise RateLimitAbort(
            f"Blocked retry sleep ({secs:.0f}s)"
        )

    _real_sleep(secs)


def fetch_station(provider, station_id):

    """
    Retrieve daily discharge for one station.

    Providers are skipped immediately if disabled.
    Catalogue and fetch operations have independent timeouts.
    """

    #---------------------------------------------------------------------------
    # Skip disabled providers BEFORE rr.find()
    #---------------------------------------------------------------------------
    if not provider or provider in disabled_providers:
        return None

    # Prevent long internal retry sleeps where time.sleep is used.
    time.sleep = _fast_fail_sleep

    try:

        #-----------------------------------------------------------------------
        # Load provider catalogue
        #-----------------------------------------------------------------------
        if provider not in provider_catalog:

            print(
                f"  Loading provider catalogue: {provider}"
            )

            signal.alarm(CATALOG_TIMEOUT)

            try:

                provider_catalog[provider] = rr.find(
                    provider=provider,      # Optional: filter by data provider (e.g., "usgs_nwis")
                    quantity="discharge",   # e.g., "discharge", "stage", "water_temperature"
                    frequency="P1D",        # ISO 8601 duration ("P1D" for daily)
                    statistic="mean",       # Filter specifically for mean values
                )

            finally:
                signal.alarm(0)

        gauges = provider_catalog[provider]

        #-----------------------------------------------------------------------
        # Normalize station ID
        #-----------------------------------------------------------------------
        if provider == "usgs_nwis":
            sid = str(station_id).strip().zfill(8)
        else:
            sid = str(station_id).strip()

        #-----------------------------------------------------------------------
        # Select station
        #-----------------------------------------------------------------------
        selected = rr.pick(
            gauges,
            station=[sid]
        )

        if selected is None or rr.series(selected).is_empty():
            return None

        #-----------------------------------------------------------------------
        # Fetch observations
        #-----------------------------------------------------------------------
        signal.alarm(FETCH_TIMEOUT)

        try:

            result = rr.fetch(
                selected,
                start=start_dt.isoformat(),
                end=end_dt.isoformat()
            )

        finally:
            signal.alarm(0)

        # Reset consecutive failure count
        provider_fails[provider] = 0

        df = result.to_pandas(annotations=True)

        if (
            df.empty or
            "time" not in df.columns or
            "value" not in df.columns
        ):
            return None

        df["time"] = pd.to_datetime(
            df["time"],
            errors="coerce"
        )

        df["value"] = pd.to_numeric(
            df["value"],
            errors="coerce"
        )

        df = df.dropna(
            subset=["time", "value"]
        )

        if df.empty:
            return None

        # Retain observations within requested period
        df = df[
            (df["time"].dt.date >= start_dt) &
            (df["time"].dt.date <= end_dt)
        ].copy()

        return None if df.empty else df

    #---------------------------------------------------------------------------
    # Rate-limit protection
    #---------------------------------------------------------------------------
    except RateLimitAbort as e:

        signal.alarm(0)

        print(
            f"  [!] Rate limited: {provider} {e}"
        )

        print(
            f"  [!] Disabling provider '{provider}' for this run."
        )

        disabled_providers.add(provider)

        return None

    #---------------------------------------------------------------------------
    # Timeout protection
    #---------------------------------------------------------------------------
    except FetchTimeout:

        signal.alarm(0)

        print(
            f"  [!] Timeout: {provider} {station_id}"
        )

        print(
            f"  [!] Disabling provider '{provider}' for this run."
        )

        disabled_providers.add(provider)

        return None

    #---------------------------------------------------------------------------
    # Other errors
    #---------------------------------------------------------------------------
    except Exception as e:

        signal.alarm(0)

        provider_fails[provider] = (
            provider_fails.get(provider, 0) + 1
        )

        print(
            f"  Failed {provider} {station_id}: "
            f"{type(e).__name__}: {e}"
        )

    finally:

        signal.alarm(0)
        time.sleep = _real_sleep

    #---------------------------------------------------------------------------
    # Disable providers after repeated failures
    #---------------------------------------------------------------------------
    if provider_fails.get(provider, 0) >= MAX_PROVIDER_FAILS:

        print(
            f"  [!] Disabling provider '{provider}' after "
            f"{MAX_PROVIDER_FAILS} consecutive failures."
        )

        disabled_providers.add(provider)

    return None


#===============================================================================
# Select stations
#===============================================================================
river = []
staid = []
pname = []
provider_list = []

ix1_list, iy1_list = [], []
ix2_list, iy2_list = [], []

station_area = []


if q_data == "redat":

    if not RR_AVAILABLE:
        raise RuntimeError(
            "RivRetrieve is required for q_data='redat'."
        )

    # Search every river in the allocated metadata
    for rivername, group in all_gauges.groupby(
        "river_name",
        sort=True
    ):

        group = group.sort_values(
            "area_CaMa",
            ascending=False
        )

        count = 0

        print(
            f"\nSearching {rivername}: "
            f"{len(group)} allocated gauges"
        )

        for _, row in group.iterrows():

            if count >= MAX_GAUGES_PER_RIVER:
                break

            sid = str(row["id"]).strip()
            prov = str(row["provider"]).strip()

            #-------------------------------------------------------------------
            # CRITICAL: skip providers BEFORE fetch_station()
            #-------------------------------------------------------------------
            if not prov or prov in disabled_providers:
                continue

            # Retrieve observations
            obs = fetch_station(prov, sid)

            if obs is None:
                continue

            rr_obs[(prov, sid)] = obs

            river.append(rivername)
            staid.append(sid)

            pname.append(
                "-".join(str(row["station"]).split())
            )

            provider_list.append(prov)

            ix1_list.append(int(row["ix1"]))
            iy1_list.append(int(row["iy1"]))

            ix2_list.append(int(row["ix2"]))
            iy2_list.append(int(row["iy2"]))

            station_area.append(
                float(row["area_CaMa"])
            )

            count += 1

            print(
                f"  {count:2d}. {sid:>12s} "
                f"{row['station'][:30]:30s} "
                f"Area={row['area_CaMa']:10.1f} "
                f"Observations={len(obs)}"
            )

        print(
            f"Selected {count} gauges for {rivername}"
        )

elif q_data == "hydat":

    for rivername in rivernames:

        grdc_id, station_loc, _, _ = hdat.get_hydat_loc(
            rivername
        )

        for sid, sname in zip(grdc_id, station_loc):

            ix1, iy1, ix2, iy2 = hdat.get_hdat_station(sid)

            river.append(rivername)
            staid.append(str(sid))
            pname.append(sname)
            provider_list.append("")

            ix1_list.append(ix1)
            iy1_list.append(iy1)

            ix2_list.append(ix2)
            iy2_list.append(iy2)

            station_area.append(np.nan)

elif q_data == "grdc":

    for rivername in rivernames:

        grdc_id, station_loc, _, _ = grdc.get_grdc_loc_v396(
            rivername,
            fname=grdc_alloc_file
        )

        for sid, sname in zip(grdc_id, station_loc):

            ix1, iy1, ix2, iy2 = grdc.get_grdc_id_v396(
                sid,
                fname=grdc_alloc_file
            )

            river.append(rivername)
            staid.append(str(sid))
            pname.append(sname)
            provider_list.append("")

            ix1_list.append(ix1)
            iy1_list.append(iy1)

            ix2_list.append(ix2)
            iy2_list.append(iy2)

            station_area.append(np.nan)

else:

    raise ValueError(f"Unknown q_data: {q_data}")


pnum = len(pname)

if pnum == 0:

    raise RuntimeError(
        "No gauges with available observations were selected. "
        "Check SKIP_PROVIDERS and provider availability."
    )

print("\nTotal selected stations:", pnum)
print("Total selected rivers:", len(set(river)))

print("\nDisabled providers at end of selection:")
print(disabled_providers)

#===============================================================================
# Convert Fortran 1-based indices to Python 0-based indices
# Preserve -999 as invalid
#===============================================================================
def fortran_to_python_index(arr):

    arr = np.asarray(
        arr,
        dtype=np.int32
    )

    return np.where(
        arr > 0,
        arr - 1,
        -999
    ).astype(np.int32)


ix1_arr = fortran_to_python_index(ix1_list)
iy1_arr = fortran_to_python_index(iy1_list)

ix2_arr = fortran_to_python_index(ix2_list)
iy2_arr = fortran_to_python_index(iy2_list)

valid_first = (
    (ix1_arr >= 0) &
    (iy1_arr >= 0) &
    (ix1_arr < nx) &
    (iy1_arr < ny)
)

if not np.all(valid_first):
    raise RuntimeError(
        "Invalid first grid-cell indices detected."
    )

has_second = (
    (ix2_arr >= 0) &
    (iy2_arr >= 0) &
    (ix2_arr < nx) &
    (iy2_arr < ny)
)

iy2_valid = iy2_arr[has_second]
ix2_valid = ix2_arr[has_second]

#===============================================================================
# Selected station information
#===============================================================================
print("\nSelected stations:")

for i in range(pnum):

    print(
        f"{river[i]:25s} {staid[i]:>12s} "
        f"{pname[i]:30s} "
        f"Area={station_area[i]:10.2f} "
        f"Grid=({ix1_arr[i]},{iy1_arr[i]}) "
        f"Second=({ix2_arr[i]},{iy2_arr[i]})"
    )

#===============================================================================
# Shared memory
#===============================================================================
shape = (N, ens_mem, pnum)

total_size = N * ens_mem * pnum

shared_opn_buf = sharedctypes.RawArray(
    ctypes.c_float,
    total_size
)

shared_asm_buf = sharedctypes.RawArray(
    ctypes.c_float,
    total_size
)

inputlist = [
    (
        dt,
        num,
        (start_dt + datetime.timedelta(days=dt)).strftime("%Y%m%d"),
        f"{num+1:03d}"
    )
    for dt in range(N)
    for num in range(ens_mem)
]

#===============================================================================
# Read CaMa-Flood output
#===============================================================================
def _extract_stations(fname):

    if not os.path.isfile(fname):
        return np.full(
            pnum,
            np.nan,
            dtype=np.float32
        )

    grid = np.memmap(
        fname,
        dtype=np.float32,
        mode="r",
        shape=(ny, nx)
    )

    vals = grid[
        iy1_arr,
        ix1_arr
    ].copy()

    if np.any(has_second):

        vals[has_second] += grid[
            iy2_valid,
            ix2_valid
        ]

    del grid

    return vals


def read_data(args):

    dt, num, date_str, numch = args

    opn = np.frombuffer(
        shared_opn_buf,
        dtype=np.float32
    ).reshape(shape)

    asm = np.frombuffer(
        shared_asm_buf,
        dtype=np.float32
    ).reshape(shape)

    fname_asm = (
        f"{assim_out}/assim_out/outflw/assim/"
        f"outflw{date_str}_{numch}.bin"
    )

    asm_vals = _extract_stations(fname_asm)

    asm[dt, num, :] = asm_vals

    if READ_OPEN:

        fname_opn = (
            f"{assim_out}/assim_out/outflw/open/"
            f"outflw{date_str}_{numch}.bin"
        )

        opn[dt, num, :] = _extract_stations(fname_opn)

    else:

        opn[dt, num, :] = asm_vals

    return 0


#===============================================================================
# Hydrograph generation
#===============================================================================
x_days = np.arange(N)

obstype = pm.obs_name()

exptype = "virtual" if obstype == "vSWOT" else "real"


def make_fig(point):

    opn = np.frombuffer(
        shared_opn_buf,
        dtype=np.float32
    ).reshape(shape)

    asm = np.frombuffer(
        shared_asm_buf,
        dtype=np.float32
    ).reshape(shape)

    opn_pt = opn[:, :, point]
    asm_pt = asm[:, :, point]

    if exptype == "virtual":

        org = np.full(N, np.nan)
        obs_label = "Reference"

    elif q_data == "hydat":

        org = np.asarray(
            hdat.hydat_dis(
                staid[point],
                syear,
                eyear,
                emon=emonth,
                eday=edate
            )
        )

        obs_label = "HYDAT"

    elif q_data == "grdc":

        org = np.asarray(
            grdc.grdc_dis(
                staid[point],
                syear,
                eyear,
                smon=smonth,
                emon=emonth,
                sday=sdate,
                eday=edate
            )
        )

        obs_label = "GRDC"

    else:

        org = np.full(N, np.nan)
        obs_label = "Reference"

    org = np.asarray(
        org,
        dtype=float
    ).ravel()

    org = np.pad(
        org[:N],
        (0, max(0, N-len(org))),
        constant_values=np.nan
    )

    fig, ax1 = plt.subplots(
        figsize=(11, 4.5)
    )

    lines, labels = [], []

    #---------------------------------------------------------------------------
    # Reference observations
    #---------------------------------------------------------------------------
    valid_org = (
        np.isfinite(org) &
        (org >= 0)
    )

    if np.any(valid_org):

        line = ax1.plot(
            x_days[valid_org],
            org[valid_org],
            color="#34495e",
            lw=2,
            label=obs_label,
            zorder=101
        )[0]

        lines.append(line)
        labels.append(obs_label)

    #---------------------------------------------------------------------------
    # RivRetrieve observations
    #---------------------------------------------------------------------------
    rr_key = (
        provider_list[point],
        str(staid[point])
    )

    rr_df = rr_obs.get(rr_key)

    if rr_df is not None and not rr_df.empty:

        try:

            rr_time = pd.to_datetime(
                rr_df["time"],
                errors="coerce"
            )

            rr_values = pd.to_numeric(
                rr_df["value"],
                errors="coerce"
            ).to_numpy(dtype=float)

            rr_days = np.array([
                (d-start_dt).days if pd.notna(d) else -9999
                for d in rr_time.dt.date
            ])

            valid_rr = (
                np.isfinite(rr_values) &
                (rr_days >= 0) &
                (rr_days < N)
            )

            if np.any(valid_rr):

                rr_daily = (
                    pd.DataFrame({
                        "day": rr_days[valid_rr],
                        "value": rr_values[valid_rr]
                    })
                    .groupby("day")["value"]
                    .mean()
                )

                line = ax1.plot(
                    rr_daily.index,
                    rr_daily.values,
                    color="#16a085",
                    lw=1.5,
                    marker=".",
                    ms=3,
                    label="RivRetrieve",
                    zorder=105
                )[0]

                # line = ax1.plot(
                #     rr_days[valid_rr],
                #     rr_values[valid_rr],
                #     color="#16a085",
                #     lw=1.5,
                #     marker=".",
                #     ms=3,
                #     label="RivRetrieve",
                #     zorder=105
                # )[0]

                lines.append(line)
                labels.append("RivRetrieve")

        except Exception as e:

            print(
                f"RivRetrieve plotting error "
                f"{river[point]} {staid[point]}: {e}"
            )

    #---------------------------------------------------------------------------
    # Open simulation
    #---------------------------------------------------------------------------
    if READ_OPEN:

        ax1.plot(
            x_days,
            opn_pt,
            color="#3498db",
            lw=0.05,
            alpha=0.25,
            zorder=102
        )

        opn_mean = ma.masked_invalid(
            ma.masked_less(opn_pt, -1e19)
        ).mean(axis=1).filled(np.nan)

        line = ax1.plot(
            x_days,
            opn_mean,
            color="#3498db",
            lw=1.2,
            label="open",
            zorder=104
        )[0]

        lines.append(line)
        labels.append("open")

    #---------------------------------------------------------------------------
    # Assimilated simulation
    #---------------------------------------------------------------------------
    ax1.plot(
        x_days,
        asm_pt,
        color="red",
        lw=0.05,
        alpha=0.3,
        zorder=103
    )

    asm_mean = ma.masked_invalid(
        ma.masked_less(asm_pt, -1e19)
    ).mean(axis=1).filled(np.nan)

    #---------------------------------------------------------------------------
    # Calculate KGE and NSE against RivRetrieve observations
    #---------------------------------------------------------------------------
    kge_value = np.nan
    nse_value = np.nan

    if rr_df is not None and not rr_df.empty:

        # Align observations to the simulation dates
        rr_time = pd.to_datetime(rr_df["time"], errors="coerce")
        rr_values = pd.to_numeric(
            rr_df["value"], errors="coerce"
        ).to_numpy(dtype=float)

        rr_days = np.array([
            (d - start_dt).days if pd.notna(d) else -9999
            for d in rr_time.dt.date
        ])

        obs_daily = np.full(N, np.nan)

        valid = (
            np.isfinite(rr_values) &
            (rr_days >= 0) &
            (rr_days < N)
        )

        # Average multiple observations occurring on the same day
        if np.any(valid):
            obs_daily = (
                pd.DataFrame({
                    "day": rr_days[valid],
                    "value": rr_values[valid]
                })
                .groupby("day")["value"]
                .mean()
                .reindex(np.arange(N))
                .to_numpy(dtype=float)
            )

        # Calculate metrics using common valid days
        sim = np.asarray(asm_mean, dtype=float)

        sim_valid, obs_valid = _valid_pair(sim, obs_daily)

        if sim_valid.size >= 2:
            kge_value = KGE(sim_valid, obs_valid)
            nse_value = NS(sim_valid, obs_valid)


    line = ax1.plot(
        x_days,
        asm_mean,
        color="#ff8021",
        lw=1.4,
        label="assimilated",
        zorder=106
    )[0]

    lines.append(line)
    labels.append("assimilated")

    #---------------------------------------------------------------------------
    # Formatting
    #---------------------------------------------------------------------------
    ax1.set_ylabel("Discharge (m$^3$/s)")
    ax1.set_xlabel("Date")

    ax1.set_xlim(0, N-1)

    ticks = np.linspace(
        0,
        N-1,
        min(8, N),
        dtype=int
    )

    ax1.set_xticks(ticks)

    ax1.set_xticklabels(
        [
            (
                start_dt +
                datetime.timedelta(days=int(d))
            ).strftime("%Y-%m-%d")
            for d in ticks
        ],
        rotation=30,
        ha="right"
    )

    ax1.ticklabel_format(
        style="sci",
        axis="y",
        scilimits=(0, 0)
    )

    ax1.yaxis.major.formatter._useMathText = True

    ax1.grid(
        True,
        ls=":",
        lw=0.5,
        alpha=0.5
    )

    if lines:

        ax1.legend(
            lines,
            labels,
            loc="upper right",
            fontsize=9,
            frameon=False
        )

    #---------------------------------------------------------------------------
    # Display performance metrics
    #---------------------------------------------------------------------------
    metric_text = (
        f"KGE = {kge_value:.3f}\n"
        f"NSE = {nse_value:.3f}\n"
        f"N = {len(sim_valid) if rr_df is not None and not rr_df.empty else 0}"
    )

    ax1.text(
        0.02, 0.97,
        metric_text,
        transform=ax1.transAxes,
        fontsize=10,
        verticalalignment="top",
        horizontalalignment="left",
        bbox=dict(
            boxstyle="round,pad=0.4",
            facecolor="white",
            edgecolor="gray",
            alpha=0.85
        )
    )
    #---------------------------------------------------------------------------
    # River name and filename
    #---------------------------------------------------------------------------
    river_name = str(river[point]).strip()

    if not river_name:

        station_name = str(pname[point]).strip()

        if "-AT-" in station_name:

            river_name = station_name.split("-AT-")[0].strip()

        elif "-RIVER-" in station_name:

            river_name = (
                station_name.split("-RIVER-")[0].strip()
                + "-RIVER"
            )

        else:

            river_name = station_name or "RIVER"

    ax1.set_title(
        f"{river_name} | {pname[point]} | "
        f"Station ID: {staid[point]} | "
        f"Area: {station_area[point]:.1f} km$^2$"
    )

    fig.tight_layout()

    station_name = "".join(
        str(pname[point])
        .replace("/", "")
        .split()
    )

    safe_river_name = (
        river_name
        .replace("/", "-")
        .replace("\\", "-")
        .replace(" ", "-")
    )

    out_path = (
        f"{assim_out}/figures/disgraph/"
        f"{safe_river_name}-{station_name}.png"
    )

    fig.savefig(
        out_path,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    return 0


#===============================================================================
# Main
#===============================================================================
if __name__ == "__main__":

    print("\nReading CaMa-Flood output...")

    with Pool(ncpus) as p:

        p.map(
            read_data,
            inputlist,
            chunksize=max(
                1,
                len(inputlist)//(ncpus*4)
            )
        )

    print("\nGenerating hydrographs...")

    with Pool(ncpus) as p:

        p.map(
            make_fig,
            range(pnum)
        )

    print(
        "\nCompleted:",
        f"{assim_out}/figures/disgraph/"
    )