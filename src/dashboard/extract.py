"""Extract dashboard datasets from the pipeline's progress.sqlite3 logs.
Usage: python3 extract.py <roman_root> <out_dir>"""
import csv, math, sqlite3, json, glob, os, sys
from datetime import datetime, timezone
ROOT, OUT = sys.argv[1], sys.argv[2]
CODE = open(__file__).read()

def db(rel): return sqlite3.connect(os.path.join(ROOT, rel))
def ts(s): return datetime.fromisoformat(s.replace('Z', '+00:00')) if s else None
def events(c, stage, run=None):
    q = "select run_id, details from events where stage=? and status!='started'"
    a = [stage]
    if run is not None: q += " and run_id=?"; a.append(run)
    return [(r, json.loads(d)) for r, d in c.execute(q + " order by id", a)]
def last_run(c, job):
    return c.execute("select max(id) from runs where job=? and status='succeeded'", (job,)).fetchone()[0]
def write(name, rows, inputs):
    meta = [{"label": "extract.py", "value": CODE, "type": "code", "lang": "python"},
            {"label": "Input", "value": ", ".join(inputs)}]
    with open(os.path.join(OUT, name + ".json"), "w") as f: json.dump({"rows": rows, "meta": meta}, f, allow_nan=False)

# 1. runs across every database
runs, evs = [], []
dbs = sorted(os.path.relpath(p, ROOT) for p in glob.glob(os.path.join(ROOT, "**/progress.sqlite3"), recursive=True))
for rel in dbs:
    c = db(rel); name = os.path.dirname(rel)
    for rid, job, st, a, b in c.execute("select id, job, status, started_at, finished_at from runs"):
        n = c.execute("select count(*) from events where run_id=?", (rid,)).fetchone()[0]
        nf = c.execute("select count(*) from events where run_id=? and status='failed'", (rid,)).fetchone()[0]
        runs.append({"key": f"{name}#{rid}", "database": name, "run_id": rid, "job": job, "status": st,
                     "started_at": a, "finished_at": b,
                     "duration_s": round((ts(b) - ts(a)).total_seconds(), 1) if b else None,
                     "events": n, "failed_events": nf})
    for eid, rid, stage, st, at, d in c.execute("select id, run_id, stage, status, recorded_at, details from events"):
        evs.append({"key": f"{name}#{eid}", "database": name, "run_id": rid, "stage": stage, "status": st,
                    "recorded_at": at, "details": d if len(d) <= 600 else d[:600] + " …"})
write("runs", runs, dbs); write("events", evs, dbs)

# 2. per-visit diagnostics for the 33-visit WFI09/F146 patch
c = db("outputs/lmc-33/progress.sqlite3")
r = last_run(c, "lmc_33_photometry")
vis = {}
_, sel = events(c, "select_visits")[-1]
for v in sel["visits"]:
    vis[v["visit"]] = {"visit": v["visit"], "block": v["block"], "utc": v["utc"].replace(" ", "T").replace("+00:00", "Z")}
for _, d in events(c, "product"):
    if d.get("visit") in vis and "median_science_unflagged" in d:
        vis[d["visit"]]["median_sky"] = d["median_science_unflagged"]
for _, d in events(c, "joint_epoch", r):
    vis[d["visit"]].update(fitted_sources=d["fitted_sources"], nuisance_sources=d["nuisance_sources"],
        astrometric_matches=d["astrometric_matches"], residual_px=d["residual_px"],
        offset_x=d["offset_xy"][0], offset_y=d["offset_xy"][1], clean_cores=d["clean_cores"])
order = sorted(vis, key=lambda k: vis[k]["utc"])
_, q = events(c, "quality_counts", r)[-1]
for i, k in enumerate(order):
    vis[k]["clean_measurements"] = q["clean_measurements_by_visit"][i]
    vis[k]["comparison_measurements"] = q["comparison_measurements_by_visit"][i]
p = db("outputs/lmc-pointing/progress.sqlite3")
pr = last_run(p, "lmc_33_pointing_diagnostics")
for _, d in events(p, "read_visit_pointing", pr):
    if d["visit"] in vis:
        vis[d["visit"]].update(jitter_major=d["jitter_major"], jitter_minor=d["jitter_minor"],
            registration_scatter=d["registration_scatter"], guide_quality=d["guide_quality"])
for i, k in enumerate(order): vis[k]["index"] = i + 1
P = os.path.join(ROOT, "outputs/lmc-33/")
ph = list(csv.DictReader(open(P + "photometry.csv")))
# Flux and its formal fit error share one throughput correction per exposure.
for row in ph:
    visit = vis.get(row["visit"])
    if visit is None or "flux_to_scaled" in visit:
        continue
    flux, scaled = float(row["flux"]), float(row["scaled_flux"])
    if flux and math.isfinite(flux) and math.isfinite(scaled):
        visit["flux_to_scaled"] = scaled / flux
write("visits", [vis[k] for k in order], ["outputs/lmc-33/progress.sqlite3", "outputs/lmc-pointing/progress.sqlite3", "outputs/lmc-33/photometry.csv"])

# 3. source 1272 local blend fits
fits = []
for _, d in events(c, "local_blend_fit"):
    for f in d.get("fits", []):
        fits.append({"key": f'{f["visit"]}|{f["target_shift_px"]}', "visit": f["visit"], "utc": vis[f["visit"]]["utc"],
                     "block": f["block"], "state": f["state"], "target_shift_px": f["target_shift_px"],
                     "target_flux": f["target_flux"], "neighbor_flux": f["neighbor_flux"],
                     "target_chi2": f["target_chi2"], "neighbor_chi2": f["neighbor_chi2"]})
write("blend_fits_1272", fits, ["outputs/lmc-33/progress.sqlite3"])

# 4. pixel-model comparison (lower weighted RMS^2 is better)
mc = []
s = db("outputs/lmc-spatial-psf/progress.sqlite3")
for _, d in events(s, "compare_pixel_models", last_run(s, "lmc_33_spatial_psf")):
    for m, blocks in d["weighted_rms_squared"].items():
        for b, v in blocks.items():
            mc.append({"key": f'{d["psf_mode"]}|{m}|{b}', "psf": d["psf_mode"], "model": m, "block": int(b), "weighted_rms2": v})
write("pixel_models_1272", mc, ["outputs/lmc-spatial-psf/progress.sqlite3"])

# 5. screen results for 1272 per PSF mode
sc = []
for _, d in events(s, "target_screen", last_run(s, "lmc_33_spatial_psf")):
    t = d["results"]["1272"]
    sc.append({"psf": d["psf_mode"], "usable_visits": int(t["usable_visits"]), "p_value": float(t["p_value"]),
               "fdr_q": float(t["fdr_q"]), "peak_z": float(t["peak_z"]), "excursions_ge_3sigma": int(t["excursions_ge_3sigma"]),
               "separation_px": float(t["separation_px"]), "ra_deg": float(t["ra_deg"]), "dec_deg": float(t["dec_deg"]),
               "status": t["status"]})
write("screen_1272", sc, ["outputs/lmc-spatial-psf/progress.sqlite3"])

# 6. pointing corrections: does adding a nuisance term explain 1272's flux excursions?
tr = []
for _, d in events(p, "source_1272", pr):
    for m, v in d["flux_after_transfer"].items():
        tr.append({"key": f'{d["archive"]}|{m}', "archive": d["archive"], "correction": m, "chi2": v["chi2"],
                   "p_value": v["p_value_conditional"], "excursions_ge_3": v["excursions_ge_3"]})
write("pointing_1272", tr, ["outputs/lmc-pointing/progress.sqlite3"])

# 7. cadence-injection blend sites
cv = db("data/simulation/cadence-validation/progress.sqlite3")
cr = cv.execute("select max(id) from runs").fetchone()[0]
sites = []
for _, d in events(cv, "injection_site", cr):
    st = d["site"]
    sites.append({"group": st["group"], "target": st["ids"][0], "neighbor": st["ids"][1],
                  "separation_px": st["separation_px"], "neighbor_to_target_flux": st["neighbor_to_target_flux"],
                  "trials": d["trials"], "null_flagged": any(d["null_flags"])})
write("blend_sites", sites, ["data/simulation/cadence-validation/progress.sqlite3"])

# 8. peak resources per run
res = []
for rel in dbs:
    c2 = db(rel); name = os.path.dirname(rel)
    for rid, d in events(c2, "resource_monitor"):
        if "peak_memory_bytes" not in d: continue
        job = c2.execute("select job from runs where id=?", (rid,)).fetchone()[0]
        res.append({"key": f"{name}#{rid}", "database": name, "run_id": rid, "job": job,
                    "peak_memory_gb": round(d["peak_memory_bytes"] / 1e9, 3),
                    "peak_cpu_cores": round(d["peak_cpu_cores"], 2), "samples": d["samples"]})
write("resources", res, dbs)
print({n: len(x) for n, x in [("runs", runs), ("events", evs), ("visits", vis), ("fits", fits), ("mc", mc), ("sc", sc), ("tr", tr), ("sites", sites), ("res", res)]})

# ---- v2: files and work area (needs outputs/lmc-33/{photometry,variability}.csv and outputs/dashboard/inventory.json)
from collections import defaultdict
inv = json.load(open(os.path.join(ROOT, "outputs/dashboard/inventory.json")))
def kind(p):
    n = os.path.basename(p)
    if n.endswith(".asdf"): return "Roman L2 image (ASDF)"
    if n.endswith(".sqlite3"): return "Progress database"
    if n.endswith(".dat"): return "OGLE catalogue"
    if n.endswith(".md"): return "Report (Markdown)"
    if "photometry" in n and n.endswith(".csv"): return "Photometry table"
    if n.endswith(".csv"): return "Table (CSV)"
    if n.endswith(".json"): return "JSON"
    return "Other"
vis_by_id = {}
for v in json.load(open(os.path.join(OUT, "visits.json")))["rows"]: vis_by_id[v["visit"]] = v
files = []
for p, size, mt in inv:
    parts = p.split("/")
    area = "/".join(parts[:2]) if len(parts) > 2 else parts[0]
    visit = None
    n = os.path.basename(p)
    if n.startswith("r0") and n.endswith(".asdf"): visit = n[1:20]
    role = ("33-visit patch" if visit in vis_by_id and "lmc-sample" in p else
            "Held-out visit" if "lmc-holdout" in p else
            "Pilot (3 visits)" if p.startswith("data/r0") else
            "Simulation" if "simulation" in p else None) if visit else None
    files.append({"path": p, "folder": area, "kind": kind(p), "bytes": size,
                  "size_mb": round(size / 1e6, 3), "modified": datetime.fromtimestamp(mt, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                  "visit": visit, "image_role": role,
                  "block": vis_by_id[visit]["block"] if visit in vis_by_id else None,
                  "utc": vis_by_id[visit]["utc"] if visit in vis_by_id else None})
write("files", files, ["outputs/dashboard/inventory.json (file listing of data/ and outputs/)"])

# sources: mean detector position per block, sky position for screened sources, affine sky fit for the rest
va = {r["source_id"]: r for r in csv.DictReader(open(P + "variability.csv"))}
pos = defaultdict(lambda: {1: [], 2: []})
for r in ph:
    pos[r["source_id"]][int(r["block"])].append((float(r["detector_x"]), float(r["detector_y"])))
def mean(l, i): return sum(a[i] for a in l) / len(l) if l else None
fit_rows = [(mean(pos[s][1], 0), mean(pos[s][1], 1), float(v["ra_deg"]), float(v["dec_deg"])) for s, v in va.items() if pos[s][1]]
import numpy as np
A = np.array([[x, y, 1] for x, y, _, _ in fit_rows]); ra = np.array([r[2] for r in fit_rows]); de = np.array([r[3] for r in fit_rows])
cra, *_ = np.linalg.lstsq(A, ra, rcond=None); cde, *_ = np.linalg.lstsq(A, de, rcond=None)
resid = np.hypot((A @ cra - ra) * math.cos(math.radians(de.mean())), A @ cde - de) * 3600
srcs = []
for s, d in pos.items():
    x1, y1 = mean(d[1], 0), mean(d[1], 1)
    v = va.get(s)
    if v: r_, d_ = float(v["ra_deg"]), float(v["dec_deg"]); sky = "catalogue"
    elif x1 is not None: r_, d_ = float(cra @ [x1, y1, 1]), float(cde @ [x1, y1, 1]); sky = "fitted"
    else: r_ = d_ = None; sky = None
    rnd = lambda v, n=2: None if v is None else round(v, n)
    srcs.append({"source_id": int(s), "ra_deg": rnd(r_, 6), "dec_deg": rnd(d_, 6), "sky_from": sky,
                 "x_block1": rnd(x1), "y_block1": rnd(y1), "x_block2": rnd(mean(d[2], 0)), "y_block2": rnd(mean(d[2], 1)),
                 "screened": v is not None, "status": v["status"] if v else "not screened",
                 "p_value": float(v["p_value"]) if v else None, "peak_z": float(v["peak_z"]) if v else None,
                 "neighbor_id": int(v["neighbor_id"]) if v and v["neighbor_id"] else None})
nus = defaultdict(int); fl = defaultdict(list)
for r in ph:
    if r["usable"] == "True": nus[r["source_id"]] += 1; fl[r["source_id"]].append(float(r["scaled_flux"]))
for s in srcs:
    s["usable_measurements"] = nus[str(s["source_id"])]
    f = fl[str(s["source_id"])]
    s["median_flux"] = round(sorted(f)[len(f) // 2], 3) if f else None
srcs.sort(key=lambda r: r["source_id"])
write("sources", srcs, ["outputs/lmc-33/photometry.csv", "outputs/lmc-33/variability.csv",
      f"RA/Dec of unscreened sources: affine fit from block-1 detector x,y on {len(fit_rows)} screened sources, rms {resid.std():.3f} arcsec"])
summary = {"measured": len(srcs), "screened": sum(row["screened"] for row in srcs),
           "visits": len(vis), "blend_review": sum(row["status"] in ("neighbor_not_measurable", "neighbor_coincident") for row in srcs)}
write("field_summary", [summary], ["outputs/lmc-33/photometry.csv", "outputs/lmc-33/variability.csv"])
print("sky fit rms arcsec", resid.std(), resid.max())

# light curves for screened sources
order = {v: i + 1 for i, v in enumerate(sorted(vis_by_id, key=lambda k: vis_by_id[k]["utc"]))}
lc = []
for r in ph:
    if r["source_id"] in va and all(math.isfinite(float(r[k])) for k in ("scaled_flux", "flux_err", "reduced_chi2")):
        lc.append({"source_id": int(r["source_id"]), "index": order[r["visit"]], "block": int(r["block"]),
                   "scaled_flux": round(float(r["scaled_flux"]), 4), "flux_err": round(float(r["flux_err"]), 4),
                   "reduced_chi2": round(float(r["reduced_chi2"]), 3), "usable": r["usable"] == "True"})
write("lightcurves", lc, ["outputs/lmc-33/photometry.csv (screened sources only)"])

# detector footprint of the analysed patch, per visit
c = db("outputs/lmc-33/progress.sqlite3")
_, cf = events(c, "common_footprint")[-1]
fp = []
for k, b in zip(sorted(vis_by_id, key=lambda k: vis_by_id[k]["utc"]), cf["bounds_by_epoch"]):
    fp.append({"visit": k, "block": vis_by_id[k]["block"], "index": order[k], "x0": b[0], "y0": b[1], "x1": b[2], "y1": b[3]})
write("footprint", fp, ["outputs/lmc-33/progress.sqlite3 (common_footprint stage, last run)"])
print(len(files), len(srcs), len(lc), len(fp))
