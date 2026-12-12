"""Offline reproduction of release-level WFI01-820 summaries (Python 3.10+)."""
import argparse
import csv
from itertools import combinations
import json
from math import cos, exp, hypot, isclose, log, log10, pi, sin, sqrt
from pathlib import Path
from statistics import median


def read_csv(root, name):
    with (root/name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def read_json(root, name):
    return json.loads((root/name).read_text())


def check(value, expected):
    if not isclose(value, float(expected), rel_tol=2e-8, abs_tol=2e-8):
        raise ValueError(f"Reproduction disagrees: {value} vs {expected}")


def solve(design, flux, sigma):
    """Small weighted linear solve with partial pivoting."""
    columns = list(zip(*design))
    weights = [1/s**2 for s in sigma]
    matrix = [[sum(w*a*b for w,a,b in zip(weights,x,z)) for z in columns]
              + [sum(w*a*b for w,a,b in zip(weights,x,flux))] for x in columns]
    size = len(columns)
    for i in range(size):
        j = max(range(i,size), key=lambda k: abs(matrix[k][i]))
        matrix[i], matrix[j] = matrix[j], matrix[i]
        pivot = matrix[i][i]
        matrix[i] = [x/pivot for x in matrix[i]]
        for j in range(size):
            if i != j:
                k = matrix[j][i]
                matrix[j] = [a-k*b for a,b in zip(matrix[j],matrix[i])]
    beta = [row[-1] for row in matrix]
    chi = sum(((y-sum(b*x for b,x in zip(beta,row)))/e)**2 for y,row,e in zip(flux,design,sigma))
    return beta, chi


def floor(t, flux, error, max_gap):
    diff = [b-a for a,b,x,y in zip(flux,flux[1:],t,t[1:]) if y-x <= max_gap]
    scatter = 1.4826*median(abs(v-median(diff)) for v in diff)/sqrt(2) if diff else 0
    return [max(e,.001,scatter) for e in error]


def bases(t, period, harmonics):
    return [func(2*pi*t*k/period) for k in harmonics for func in (cos,sin)]


def timing_summary(root):
    report = read_json(root, "data/derived/independent_period_report.json")
    variants = {r["method"]:r for r in [report["primary"],*report["sensitivity"]]}
    visits = {r["visit"]:float(r["elapsed_hours"]) for r in read_csv(root,"data/timeseries/independent_target.csv")}
    photometry = read_csv(root,"data/timeseries/independent_aperture_replay.csv")
    results = {}
    for radius in ("2.5","3.0","3.5"):
        for variant in ("raw","ensemble"):
            use = [r for r in photometry if float(r["aperture_radius_px"])==float(radius) and r[f"{variant}_usable"]=="True"]
            t = [visits[r["visit"]] for r in use]
            t = [x-t[0] for x in t]
            y = [float(r[f"{variant}_relative_flux"])-1 for r in use]
            e = [float(r[f"{variant}_relative_error"]) for r in use]
            label = "weighted_"+f"{float(radius):g}"+"px"+("_raw" if variant=="raw" else "_differential" if radius=="3.0" else "")
            archived = variants[label]["fixed_period"]
            period = archived["period_hours"]
            groups = [0]
            for a,b in zip(t,t[1:]):
                groups.append(groups[-1]+int(b-a>.5))
            blocks = [[int(j==group) for j in range(groups[-1]+1)] for group in groups]
            sigma = floor(t,y,e,min(.5,2*median(b-a for a,b in zip(t,t[1:]))))
            design = [b+bases(x,period,(1,2)) for x,b in zip(t,blocks)]
            beta, chi = solve(design,y,sigma)
            _, null = solve(blocks,y,sigma)
            amplitude = 100*hypot(*beta[-4:-2])
            delta_bic = null-chi-4*log(len(t))
            check(amplitude,archived["semiamplitude_percent"])
            check(delta_bic,archived["delta_bic_flat_minus_period"])
            assert len(t)==archived["visits"]
            results[label] = dict(visits=len(t), period_hours=period, semiamplitude_percent=amplitude,
                                  scaled_formal_error_pp=archived["scaled_formal_error_pp"], delta_bic_flat_minus_period=delta_bic)
            if radius=="3.0":
                sigma = floor(t,y,sigma,5/60)
                coefficients, equal_chi = solve(design,y,sigma)
                orbital = [row+bases(x,2*period,(1,3)) for x,row in zip(t,design)]
                _, orbit_chi = solve(orbital,y,sigma)
                grid = [i*period/2048 for i in range(2048)]
                trough = min(grid,key=lambda x:sum(a*b for a,b in zip(coefficients[-4:],bases(x,period,(1,2)))))
                profile = []
                for x in t:
                    cycle = (x-trough)/period
                    sign = 1 if round(cycle)%2 else -1
                    profile.append(-.5*sign*exp(-.5*((cycle-round(cycle))/.10)**2))
                fitted, _ = solve([row+[v] for row,v in zip(design,profile)],y,sigma)
                delta = orbit_chi-equal_chi+4*log(len(t))
                contrast = 100*fitted[-1]
                check(delta,variants[label]["alternating_minima"]["delta_bic_orbit_minus_equal"])
                check(contrast,variants[label]["alternating_minima"]["odd_minus_even_depth_pp"])
                results[label].update(tested_orbit_hours=2*period, delta_bic_orbit_minus_equal=delta,
                                      odd_minus_even_depth_pp=contrast)
    return results


def q_summary(root):
    report = read_json(root,"data/multiband/q_photometry_report.json")
    data = read_csv(root,"data/multiband/exposures.csv")
    bands = {}
    for band, original in report["bands"].items():
        rows = [r for r in data if r["estimator"]=="adopted" and r["filter"]==band]
        detected = [(float(r["flux_microjy"]),float(r["error_microjy"])) for r in rows if r["status"]=="measured"]
        if not detected:
            assert original["status"]=="no_qualified_detection"
            bands[band] = dict(status=original["status"], upper_3sigma_microjy=original.get("upper_3sigma_microjy"))
            continue
        best,error = min(detected,key=lambda row:row[1]/row[0])
        fluxes = [f for f,_ in detected]
        flux = median(fluxes)
        error = max(error,(max(fluxes)-min(fluxes))/2)
        magnitude = -2.5*log10(flux/3.631e9)
        mag_error = 2.5/log(10)*error/flux
        for key,value in dict(flux_microjy=flux,error_microjy=error,ab_mag=magnitude,ab_mag_error=mag_error).items():
            check(value,original[key])
        bands[band] = dict(status=original["status"], flux_microjy=flux, error_microjy=error,
                           ab_mag=magnitude, ab_mag_error=mag_error)
    colors = {}
    for a,b in combinations([k for k,v in bands.items() if v["status"]=="measured"],2):
        left,right = bands[a],bands[b]
        color = left["ab_mag"]-right["ab_mag"]
        error = hypot(left["ab_mag_error"],right["ab_mag_error"])
        phase = hypot(error,sqrt(2)*report["phase_scale_per_band_mag"])
        archived = report["ab_colors"][f"{a}-{b}"]
        for key,value in dict(ab_color=color,measurement_error=error,error_with_phase_scale=phase).items():
            check(value,archived[key])
        colors[f"{a}-{b}"] = dict(ab_color=color,error_with_phase_scale=phase)
    return dict(bands=bands,colors=colors)


def checks_of_archived_summaries(root):
    pl = read_json(root,"data/derived/period_luminosity_report.json")
    rows = read_csv(root,"data/derived/period_luminosity_comparison.csv")
    for row in rows:
        slope,intercept,*_ = pl["published_relations"][row["mode"]][row["diagnostic"]]
        expected = slope*log10(pl["period_days"])+intercept
        check(expected,row["expected"])
        posterior = pl["tests"][row["test"]]["synthetic_photometry"][row["filter_family"]][row["diagnostic"]]
        for key in ("median","p16","p84"):
            check(posterior[key]-expected,row[f"residual_{key}"])
    modes = read_json(root,"data/derived/second_mode_report.json")
    periodograms = read_csv(root,"data/derived/periodograms.csv")
    peaks = {}
    for window, result in modes["tests"].items():
        lobe = [row for row in periodograms if row["search_window"] == window]
        peaks[window] = {}
        for cohort in ("original", "independent"):
            statistic = f"{cohort}_delta_chi2"
            peak = max(lobe, key=lambda row: float(row[statistic]))
            frequency = float(peak["frequency_per_hour"])
            check(frequency, result[f"{cohort}_peak"]["frequency_per_hour"])
            check(float(peak[statistic]), result[f"{cohort}_peak"]["delta_chi2"])
            peaks[window][cohort] = dict(period_hours=1/frequency, delta_chi2=float(peak[statistic]))
    recovery = read_csv(root,"data/derived/recovery.csv")
    assert len(recovery)==len(modes["injection_recovery"])
    for row,archived in zip(recovery,modes["injection_recovery"]):
        for key,value in archived.items():
            assert row[key]==value if key=="window" else float(row[key])==value
    survey = read_json(root,"data/derived/catalog_assessment.json")["surveys"]
    return dict(period_luminosity_rows=len(rows), periodogram_peaks=peaks,
                recovery=[dict(r,scan_fraction=int(r["independent_ratio_scan_recovered"])/int(r["trials"]),
                               transfer_fraction=int(r["transferred_period_recovered"])/int(r["trials"])) for r in recovery],
                catalogs_checked=len(survey), matches_within_2_arcsec=sum(r["matches_in_search_radius"] for r in survey.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    print(json.dumps(dict(timing=timing_summary(args.root),multiband=q_summary(args.root),
                          archived=checks_of_archived_summaries(args.root)),indent=2,allow_nan=False))
