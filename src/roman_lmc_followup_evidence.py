"""Follow up development alerts with published periods and exact catalog cones."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_followup_pixels import ORIGINAL, WORK, csv_rows
from roman_lmc_followup_scoring import load_flux, usable
from roman_lmc_microstamps_secondary import centered
from roman_lmc_night_errors import error_arms
from roman_lmc_night_transits import fractions, prepare
from roman_lmc_offline_refinement import archive_results
from roman_lmc_repeat_catalogs import GAIA, SIMBAD, key, official_vsx, tap_query
from validate_source import csv_output

RESULTS = Path('/reported')
OGLE = 'https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/rrlyr/'


def published_periods(audit, destination):
    expected = {r['known_catalog_id'] for r in audit if r['known_catalog_id']}
    fundamental = Path('/evidence/catalogs/rrlyr_RRab.dat')
    period = {}
    for line in fundamental.read_text().splitlines():
        if line.split() and line.split()[0] in expected:
            words = line.split()
            period[words[0]] = [float(words[3])*24]
    missing = expected-set(period)
    if missing:
        try:
            raw = requests.get(OGLE+'RRd.dat',timeout=20)
            raw.raise_for_status()
            matched = []
            for line in raw.text.splitlines():
                if line.split() and line.split()[0] in missing:
                    words = line.split()
                    period[words[0]] = [float(words[3])*24,float(words[11])*24]
                    matched.append(line)
            write_json(destination/'ogle_rrd_rows.json',dict(source=OGLE+'RRd.dat',matched_rows=matched))
        except requests.RequestException as exc:
            write_json(destination/'ogle_rrd_rows.json',dict(source=OGLE+'RRd.dat',error=type(exc).__name__))
    return period


def compare_physical_models(data, rows, periods):
    output = []
    for r in rows:
        source = int(r['source'])
        j = np.flatnonzero(data['source']==source)[0]
        f,e = data['rates'][2,:,:,j].T
        use = usable(data['time'],data['segments'],np.array([f,e]))
        if use is None:
            continue
        t,b = data['time'][use],data['segments'][use]
        p = float(r['period'])
        component = fractions(t,p,float(r['epoch']),float(r['duration_minutes'])/60)[:,None]
        weight,_ = error_arms(t,b,np.array([f[use],e[use]]),(1.,0.),component)[2]
        y,error,d = prepare(b,f[use],weight,component)
        box_gain = float((y@d[:,0])**2)
        published = periods.get(source,[])
        if published:
            columns = []
            for pp,n in zip(published,(3,2),strict=False):
                for k in range(1,n+1):
                    phi = 2*np.pi*k*t/pp
                    columns.extend((np.sin(phi),np.cos(phi)))
            x = centered(np.column_stack(columns),b,error**-2)/error[:,None]
            q = np.linalg.qr(x,mode='reduced')[0]
            gain = float(np.sum((y@q)**2)-box_gain-(x.shape[1]-1)*np.log(len(y)))
            best = None
        else:
            grid = np.linspace(1/22,1/2,280)
            gain = []
            for frequency in grid:
                phi = 2*np.pi*frequency*t
                x = centered(np.column_stack((np.sin(phi),np.cos(phi))),b,error**-2)/error[:,None]
                q = np.linalg.qr(x,mode='reduced')[0]
                gain.append(np.sum((y@q)**2))
            i = int(np.argmax(gain))
            best = 1/grid[i]
            gain = float(gain[i]-box_gain-np.log(len(y))-2*np.log(len(grid)))
        output.append(dict(source=source,box_period_hours=p,published_period_hours='|'.join(map(str,published)),
                           exploratory_sine_period_hours=best,pulsation_model_advantage=gain,visits=int(use.sum())))
    return output


def main():
    audit = csv_rows(archived(RESULTS/'alert_audit.csv'))
    raw = csv_rows(archived(ORIGINAL/'holdout_transit_trials.csv'))
    targets = [dict(source=int(r['source']),patch=r['patch'],ra_deg=float(r['sky_ra']),dec_deg=float(r['sky_dec']))
               for r in raw if r['baseline_alert']=='True']
    known = {int(r['source']):r['known_catalog_id'] for r in audit if r['known_catalog_id']}
    unresolved = [r for r in targets if r['source'] not in known]
    destination = WORK/'targeted_catalogs'
    destination.mkdir(exist_ok=True)
    with progress_run(WORK/'progress.sqlite3','wfi09_followup_evidence') as record:
        with resource_log(WORK/'evidence_resources.csv',working_set_guard=True) as resource:
            record('alert_period_and_catalog_checks','started',targets=len(targets))
            periods = published_periods(audit,destination)
            source_periods = {s:periods[name] for s,name in known.items() if name in periods}
            dev = csv_rows(archived(RESULTS/'development_trials.csv'))
            local = [r for r in dev if r['arm']=='local' and int(r['source']) in {x['source'] for x in targets}]
            data = load_flux(archived(RESULTS/'develop_flux.npz'))
            models = compare_physical_models(data,local,source_periods)
            csv_output(WORK/'alert_period_evidence.csv',models)

            def lookup(label, endpoints):
                errors = []
                for endpoint in endpoints:
                    try:
                        return dict(status='queried',endpoint=endpoint,
                                    matches=tap_query(label,endpoint,destination,unresolved))
                    except (requests.RequestException,ValueError,OSError) as exc:
                        errors.append(dict(endpoint=endpoint,error=type(exc).__name__))
                return dict(status='unavailable',errors=errors)

            def vsx(lead):
                try:
                    return dict(status='queried',matches=official_vsx(lead,destination))
                except (requests.RequestException,ValueError,OSError) as exc:
                    return dict(status='unavailable',error=type(exc).__name__)

            with ThreadPoolExecutor(max_workers=2) as pool:
                names,urls = ('gaia_dr3','simbad'),((GAIA,),SIMBAD)
                catalogs = dict(zip(names,pool.map(lookup,names,urls),strict=True))
                vsx_results = dict(zip(map(key,unresolved),pool.map(vsx,unresolved),strict=True))
                catalogs['aavso_vsx'] = dict(status='queried' if all(
                    v['status']=='queried' for v in vsx_results.values()) else 'partial',results=vsx_results)
            result = dict(targeted=[key(r) for r in unresolved],published_periods_hours=periods,
                          catalog_results=catalogs,local_rrab_sha256=sha(Path('/evidence/catalogs/rrlyr_RRab.dat')))
            write_json(WORK/'alert_targeted_catalogs.json',result)
            record('alert_period_and_catalog_checks','succeeded',models=len(models),
                   catalogs={k:v['status'] for k,v in catalogs.items()})
        record('resource_monitor','succeeded',**resource)
    archive_results(WORK,RESULTS)


if __name__=='__main__':
    main()
