"""Score and calibrate an exploratory Roman LMC variability sweep."""
import argparse
from collections import Counter
import hashlib
import csv
import json
from pathlib import Path
import signal

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.timeseries import LombScargle
import numpy as np
from photutils.psf import ImagePSF
from scipy.stats import beta

from catalog_match import parse_catalog
from expanded_sample import stop, write_json
from progress import checkpoint_transaction, progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_dense_photometry import fit_rate
from roman_lmc_discovery_pixels import FRESH, PATCHES, RADIUS, SEED, STAMP_HALF
from roman_visit_precision import aperture
from validate_source import csv_output

FAMILIES = ('pulsation', 'eclipse', 'single_dip', 'flare')
SCORES = ('variability', 'periodic', 'excursion')
MIN_PERIOD_HOURS = .3
MAX_PERIOD_HOURS = 8.
EXTREMA_WINDOW = 5/60
MIN_POINTS = 15
CANDIDATES_PER_PATCH = 50


def blocks(times, gap):
    return np.split(np.arange(len(times)), np.flatnonzero(np.diff(times) > gap) + 1)


def measures(time, flux, error):
    valid = np.isfinite(flux) & np.isfinite(error) & (error > 0)
    slots = np.flatnonzero(valid)
    if len(slots) < MIN_POINTS:
        return None
    t, f, e = time[valid], flux[valid], error[valid]
    visits = blocks(t, .5)
    level = np.nanmedian(f)
    if level <= 0:
        return None
    values = f/level - 1
    for segment in visits:
        values[segment] -= np.median(values[segment])
    e = e/level
    close = np.diff(t) <= EXTREMA_WINDOW
    adjacent = np.diff(values)[close]
    white = (.7413 * np.median(abs(adjacent - np.median(adjacent))) if len(adjacent) else 0.)
    scale = np.maximum(e, white)
    z = values/scale
    j = z[:-1][close] * z[1:][close]
    stetson = np.mean(np.sign(j)*np.sqrt(abs(j))) if len(j) else 0.
    rchi = np.mean(z*z) * len(z)/max(1, len(z)-len(visits))
    variability = max(np.log1p(rchi), np.log1p(max(0.,stetson))*1.5)
    longest = max(np.ptp(t[segment]) for segment in visits if len(segment))
    period, power, periodic = None, 0., 0.
    max_period = min(MAX_PERIOD_HOURS, longest/2)
    if max_period > MIN_PERIOD_HOURS and np.std(values) > 0:
        resolution = 1 / (5 * max(longest, max_period))
        frequency = np.arange(1/max_period, 1/MIN_PERIOD_HOURS + 1e-9, resolution)
        # Evaluate each observing segment independently to avoid aliases from multiday gaps.
        segment = max(visits, key=lambda group: np.ptp(t[group]))
        if len(segment) >= MIN_POINTS:
            p = LombScargle(t[segment], values[segment], scale[segment]).power(
                frequency, method='fast', assume_regular_frequency=True)
            if np.isfinite(p).any():
                peak = int(np.nanargmax(p))
                period, power = float(1 / frequency[peak]), float(np.clip(p[peak], 0, 1-1e-9))
                periodic = -np.log1p(-power) * (len(segment)-3)/2
    event = dict(statistic=0., sign=0, delta_fraction=0., first=None, last=None, event_visits=0)
    for seg in blocks(t, EXTREMA_WINDOW):
        if len(seg) < 7:
            continue
        y = values[seg]
        var = scale[seg]**2
        cumulative = np.r_[0., y.cumsum()]
        noise = np.r_[0., var.cumsum()]
        for length in range(3, min(15, len(seg)-4)+1):
            starts = np.arange(2, len(seg)-length-1)
            ends = starts + length
            delta = (cumulative[ends]-cumulative[starts])/length
            delta -= (cumulative[starts]-cumulative[starts-2]+cumulative[ends+2]-cumulative[ends])/4
            variance = (noise[ends]-noise[starts])/length**2
            variance += (noise[starts]-noise[starts-2]+noise[ends+2]-noise[ends])/16
            significance = abs(delta)/np.sqrt(variance)
            peak = int(np.argmax(significance))
            if significance[peak] > event['statistic']:
                event = dict(statistic=float(significance[peak]), sign=int(np.sign(delta[peak])),
                             delta_fraction=float(delta[peak]), first=int(slots[seg[starts[peak]]]),
                             last=int(slots[seg[ends[peak]-1]]), event_visits=length)
    return dict(measurements=len(slots), chi2=float(rchi), stetson_j=float(stetson), period_hours=period,
                ls_power=power, phased_baseline_hours=float(longest), white_scatter=float(white),
                median_fractional_formal_noise=float(np.median(e)), event=event,
                raw=[float(variability), float(periodic), float(event['statistic'])])


def injected_curve(values, k, star, family, split, fitted, truth, source_rate):
    rng = np.random.default_rng(SEED + 10_000 * split + 9 * int(star) + FAMILIES.index(family))
    t, width = values['time'], values['widths']
    groups = blocks(t, EXTREMA_WINDOW)
    segment = max(groups, key=len)
    amplitude = (.05, .10, .20, .30)[(star//3) % 4]
    period = (.42, .63, .96, 1.38)[star % 4]
    duration_visits = (3, 5, 8)[star % 3]
    duration = duration_visits * np.median(np.diff(t[segment])) if len(segment)>1 else .1
    middle = rng.uniform(t[segment[0]] + .25*np.ptp(t[segment]),
                         t[segment[0]] + .75*np.ptp(t[segment]))
    sample = t[:,None] + width[:,None]*np.linspace(-.5,.5,9)[None,:]
    if family == 'pulsation':
        fraction = np.sin(2*np.pi*(sample-middle)/period).mean(axis=1)
    elif family == 'eclipse':
        phase = (sample-middle+.5*period) % period-.5*period
        fraction = -(abs(phase)<=min(duration/2, period/8)).mean(axis=1)
    elif family == 'single_dip':
        fraction = -(abs(sample-middle)<=duration/2).mean(axis=1)
    else:
        phase = (sample-middle)/duration
        fraction = np.where((phase>=-.17)&(phase<=.83),
                            np.where(phase<0,1+phase/.17,np.exp(-4*phase)),0).mean(axis=1)
    active = np.zeros(len(t), dtype=bool)
    active[segment] = True
    fraction = np.where(active, fraction, 0.)
    base = values['flux'][:, star]
    error = values['error'][:, star]
    output = base.copy()
    if not np.isfinite(source_rate) or source_rate <= 0:
        return (output,error), dict(usable=False, amplitude=amplitude, duration_hours=float(duration), period_hours=period,
                                    exclusion='no_qualified_native_source_rate')
    yy, xx = np.indices((2*STAMP_HALF+1, 2*STAMP_HALF+1))
    successful = 0
    for i in np.flatnonzero(fraction):
        image, err, bad = values['stamps'][i, k]
        center = values['injection_centers'][i,k]
        if not np.isfinite(center).all() or not np.isfinite(values['factor'][i]):
            continue
        mask = bad.astype(bool)
        dx = .06 if i%2 else -.06
        model = np.maximum(truth.evaluate(xx,yy,1.,center[0]+dx,center[1]-dx),0.)
        model = np.where(mask,0.,model/max(1e-12,model.sum()))
        changed = image + model*(fraction[i]*amplitude*source_rate)
        original = aperture((image,err,None,mask,0.),center,fitted,RADIUS,retain_signed_flux=True)[0]
        modified = aperture((changed,err,None,mask,0.),center,fitted,RADIUS,retain_signed_flux=True)[0]
        if np.isfinite(original) and np.isfinite(modified):
            output[i] += (modified-original)/values['factor'][i]
            successful += 1
    inside = np.flatnonzero((abs(fraction)>.1)&np.isfinite(output))
    if family in ('eclipse','pulsation'):
        usable = successful >= 8 and len(inside)>0 and np.ptp(t[inside])>=2*period
    else:
        shoulders = (np.isfinite(base) & (fraction==0) & active &
                     (abs(t-middle)<2*duration))
        usable = successful>=3 and (shoulders & (t<middle)).sum()>=2 and (shoulders & (t>middle)).sum()>=2
    truth_info = dict(usable=bool(usable), amplitude=amplitude, duration_hours=float(duration),
                      period_hours=period, center_hours=float(middle), successful_pixels_visits=successful,
                      injected_start=int(inside[0]) if len(inside) else None,
                      injected_end=int(inside[-1]) if len(inside) else None,
                      injected_sign=1 if family=='flare' else -1)
    return (output,error), truth_info


def native_source_rate(values,k,star,fitted,truth,neighbors):
    rates=[]
    for i in values['train']:
        image,err,bad=values['stamps'][i,k]
        center=values['injection_centers'][i,k]
        if not np.isfinite(center).all():
            continue
        native=values['centers'][i]
        local_neighbors=native[neighbors]-native[star]+center
        if not np.isfinite(local_neighbors).all():
            continue
        rate=fit_rate((image,err,None,bad.astype(bool),0.),center,local_neighbors,fitted,truth,i)[0]
        if np.isfinite(rate) and rate>0:
            rates.append(rate)
    return float(np.median(rates)) if len(rates)>=3 else np.nan


def standardized(scored, reference):
    raw = np.asarray(scored['raw'])
    return (np.log1p(raw)-reference[0])/reference[1]


def calibrate(scored, values):
    groups = {}
    for blend in (0,1):
        for b in range(3):
            training = [j for j in scored if values['role'][j]==0 and not values['reserved'][j]
                        and j not in values['trials'] and int(values['ratio'][j]>.25)==blend and values['bins'][j]==b]
            if len(training)<25:
                training = [j for j in scored if values['role'][j]==0 and not values['reserved'][j]
                            and j not in values['trials']]
            if len(training)<8:
                raise ValueError('Too few disjoint development control stars')
            raw = np.log1p([scored[j]['raw'] for j in training])
            location = np.median(raw,axis=0)
            scale = np.maximum(1.4826*np.median(abs(raw-location),axis=0),.08)
            threshold = max(4.,float(np.quantile(((raw-location)/scale).max(axis=1), .99)))
            groups[(blend,b)] = (location,scale,threshold,len(training))
    return groups


def matches_injection(result, group, truth, family, time):
    standardized_scores = standardized(result,group)
    if family in ('eclipse','pulsation'):
        period = result['period_hours']
        if period is None or standardized_scores[1]<group[2]:
            return False
        harmonics = (1.,.5,2.) if family=='eclipse' else (1.,)
        return any(abs(period/truth['period_hours']-p)<p*.10 for p in harmonics)
    event = result['event']
    if event['first'] is None or event['sign']!=truth['injected_sign']:
        return False
    first,last = truth['injected_start'], truth['injected_end']
    if first is None:
        return False
    intersects = event['first']<=last and event['last']>=first
    center = (time[event['first']]+time[event['last']])/2
    return bool(standardized_scores[2]>=group[2] and event['statistic']>=5 and intersects and
                abs(center-truth['center_hours'])<=truth['duration_hours'])


def cohort_summary(trials):
    result = {}
    for family in FAMILIES:
        all_rows = [row for row in trials if row['family']==family and row['split']==1]
        usable = [row for row in all_rows if row['usable']]
        result[family] = dict(scheduled=len(all_rows), usable=len(usable),
                              recovered=sum(row['recovered'] for row in usable))
    return result


def detailed_trials(trials):
    groups={}
    for row in trials:
        if row['split']!=1:
            continue
        duration=round(60*row['duration_hours'],1) if row['family'] in ('single_dip','flare') else None
        period=row['period_hours'] if row['family'] in ('pulsation','eclipse') else None
        key=(row['family'],row['brightness_bin'],row['crowding']>.25,row['amplitude'],duration,period)
        result=groups.setdefault(key,dict(family=key[0],brightness_bin=key[1],blended=key[2],amplitude=key[3],
                                          duration_minutes=duration,period_hours=period,scheduled=0,usable=0,recovered=0))
        result['scheduled']+=1
        result['usable']+=row['usable']
        result['recovered']+=row['recovered']
    return list(groups.values())


def search(output, record, patches=None):
    all_trials, all_candidates, scores, reports = [], [], [], {}
    with checkpoint_transaction(output / 'progress.sqlite3') as db:
        db.execute('''CREATE TABLE IF NOT EXISTS scores (
          patch TEXT, source INTEGER, score REAL, detector TEXT, alert INTEGER, control INTEGER, payload TEXT,
          PRIMARY KEY (patch,source))''')
        db.execute('''CREATE TABLE IF NOT EXISTS injections (
          patch TEXT, source INTEGER, family TEXT, split INTEGER, usable INTEGER, recovered INTEGER, payload TEXT,
          PRIMARY KEY (patch,source,family))''')
    for patch in patches or PATCHES:
        checkpoint = output / f'{patch}_pixels.npz'
        meta = json.loads((output / f'{patch}_extraction.json').read_text())
        if sha(checkpoint)!=meta['checkpoint_sha256']:
            raise ValueError('Photometry checkpoint checksum failed for '+patch)
        with np.load(checkpoint,allow_pickle=False) as loaded:
            values = {key:loaded[key] for key in loaded.files if key not in ('flags','visit')}
        t = values['time']
        results = {}
        eligible = np.flatnonzero(values['eligible'])
        for j in eligible:
            result = measures(t,values['flux'][:,j],values['error'][:,j])
            if result is not None:
                results[int(j)]=result
        issued, details = [], []
        groups = calibrate(results,values)
        controls = 0
        control_alerts = 0
        for j in eligible:
            j = int(j)
            control = bool(values['role'][j]==2 and not values['reserved'][j])
            entry = dict(patch=patch, source=j, ra_deg=float(values['sky'][0,j]), dec_deg=float(values['sky'][1,j]),
                         crowding=float(values['ratio'][j]), brightness_bin=int(values['bins'][j]),
                         qualification_snr=float(values['snr'][j]), control=control)
            if j not in results:
                details.append(dict(entry,status='insufficient_searchable_visits',score=None,detector=None,alert=False))
                continue
            raw = results[j]
            group = groups[(int(entry['crowding']>.25),entry['brightness_bin'])]
            z = standardized(raw,group)
            if raw['event']['statistic']<5:
                z[2] = np.minimum(z[2],0.)
            detector_arg = int(np.argmax(z))
            alert = bool(z[detector_arg]>=group[2])
            controls += control
            control_alerts += control and alert
            entry.update(status='searched',score=float(z[detector_arg]),threshold=group[2],
                         detector=SCORES[detector_arg],alert=alert, **raw)
            details.append(entry)
            if alert:
                issued.append(entry)
        issued.sort(key=lambda entry: -entry['score'])
        all_candidates.extend(issued[:CANDIDATES_PER_PATCH])
        scores.extend(details)
        truth = ImagePSF(values['truth'],oversampling=4)
        fitted = ImagePSF(values['fitted'],oversampling=4)
        trials = []
        from scipy.spatial import cKDTree
        tree = cKDTree(values['xy'])
        for k, star in enumerate(values['trials']):
            source = int(star)
            if source not in results:
                continue
            split = int(values['role'][star])
            group = groups[(int(values['ratio'][star]>.25),int(values['bins'][star]))]
            neighbor_ids=tree.query_ball_point(values['xy'][star],10.)
            neighbor_ids=sorted((j for j in neighbor_ids if j!=star and
                               values['brightness'][j]>=.02*values['brightness'][star]),
                               key=lambda j:-values['brightness'][j])[:5]
            source_rate=native_source_rate(values,k,source,fitted,truth,neighbor_ids)
            for family in FAMILIES:
                data, info = injected_curve(values,k,source,family,split,fitted,truth,source_rate)
                info = dict(info, patch=patch, source=source, split=split, family=family,
                            brightness_bin=int(values['bins'][star]), crowding=float(values['ratio'][star]))
                injected_score = measures(t,*data) if info['usable'] else None
                # Existing unmatched signals are kept in the held-out denominator.
                recovered = bool(injected_score and matches_injection(injected_score,group,info,family,t)
                                 and not matches_injection(results[source],group,info,family,t))
                trials.append(dict(info,recovered=recovered))
        all_trials.extend(trials)
        report = dict(eligible=len(eligible), scored=len(results), alerts=len(issued), exported=min(len(issued),50),
                      independent_control_stars=controls, raw_control_alerts=control_alerts,
                      raw_control_upper_95=float(beta.ppf(.95,control_alerts+1,controls-control_alerts))
                        if controls and control_alerts<controls else 1.,
                      injections=cohort_summary(trials), extraction=meta,
                      development_calibration={f'{blend}:{b}': [g[0].tolist(),g[1].tolist(),g[2],g[3]]
                                               for (blend,b),g in groups.items()})
        reports[patch] = report
        with checkpoint_transaction(output / 'progress.sqlite3') as db:
            db.execute('DELETE FROM scores WHERE patch=?',(patch,))
            db.execute('DELETE FROM injections WHERE patch=?',(patch,))
            db.executemany('INSERT OR REPLACE INTO scores VALUES (?,?,?,?,?,?,?)', [
                (patch, row['source'], row['score'], row['detector'], row['alert'], row['control'], json.dumps(row))
                for row in details])
            db.executemany('INSERT OR REPLACE INTO injections VALUES (?,?,?,?,?,?,?)', [
                (patch,row['source'],row['family'],row['split'],row['usable'],row['recovered'],json.dumps(row))
                for row in trials])
        record('blind_variability_search', 'succeeded', patch=patch, result=report)
    write_json(output / 'candidate_queue.json', all_candidates)
    fields = ['patch','source','ra_deg','dec_deg','status','control','detector','score','threshold','alert',
              'measurements','chi2','stetson_j','period_hours','crowding','brightness_bin','qualification_snr']
    csv_output(output / 'all_source_scores.csv', [{f: row.get(f) for f in fields} for row in scores], fields=fields)
    trial_fields = sorted({key for row in all_trials for key in row})
    csv_output(output / 'native_pixel_injections.csv', all_trials, fields=trial_fields)
    write_json(output / 'm_discovery_search.json', dict(method='weighted_native_3px',
               analysis_source_sha256=sha(Path(__file__)), status='exploratory', patches=reports,
               heldout_injections=cohort_summary(all_trials), heldout_injection_strata=detailed_trials(all_trials)))


REMOTE = {
    'ogle_iii_lpv': 'J/AcA/59/239/catalog',
    'gaia_dr3_variables': 'I/358/varisum',
    'gaia_dr3_sources': 'I/355/gaiadr3',
    'macho_variables': 'II/247',
    'macho_eclipsers': 'J/ApJ/663/249/table1',
    'eros2_periodic': 'J/A+A/566/A43',
}
OGLE_III_URL='https://ftp.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/lpv/ident.dat'


def catalog_coordinates(table):
    if {'RA_ICRS','DE_ICRS'} <= set(table.colnames):
        ra,dec = table['RA_ICRS'],table['DE_ICRS']
        coords = SkyCoord(ra,dec,unit=u.deg)
        if {'pmRA','pmDE'} <= set(table.colnames):
            pma,pmd = (np.asarray(table[col].filled(np.nan) if hasattr(table[col],'filled') else table[col],
                                  dtype=float) for col in ('pmRA','pmDE'))
            # The small-angle update is appropriate for Gaia DR3 over 10.9 years.
            years = 2026.9-2016.
            ra = coords.ra.deg+np.nan_to_num(pma)*years/(3_600_000*np.cos(coords.dec.rad))
            dec = coords.dec.deg+np.nan_to_num(pmd)*years/3_600_000
            return SkyCoord(ra,dec,unit=u.deg)
        return coords
    ra,dec = table['RAJ2000'],table['DEJ2000']
    return SkyCoord(ra,dec,unit=(u.hourangle,u.deg) if ra.dtype.kind in 'SUO' else u.deg)


def remote_catalogs(output, record, patches=None):
    from concurrent.futures import ThreadPoolExecutor
    from io import BytesIO, StringIO
    from astropy.table import Table
    from astroquery.vizier import Vizier
    import requests
    from tempfile import NamedTemporaryFile

    def gaia_table(key):
        join = ('JOIN gaiadr3.vari_summary v ON g.source_id=v.source_id'
                if key=='gaia_dr3_variables' else '')
        query = ('SELECT TOP 100000 g.source_id,g.ra,g.dec,g.pmra,g.pmdec FROM gaiadr3.gaia_source g '
                 f'{join} WHERE 1=CONTAINS(POINT(g.ra,g.dec),'
                 f'CIRCLE({center.ra.deg:.9f},{center.dec.deg:.9f},{radius.to_value(u.deg):.9f}))')
        with requests.get('https://gea.esac.esa.int/tap-server/tap/sync', params=dict(
                REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),timeout=45) as response:
            response.raise_for_status()
            table=Table.read(BytesIO(response.content),format='ascii.csv')
        if len(table)>=100000:
            raise ValueError('Gaia result exceeds the query row limit')
        table.rename_columns(['source_id','ra','dec','pmra','pmdec'],['Source','RA_ICRS','DE_ICRS','pmRA','pmDE'])
        return [table]

    def ogle_table():
        table_path=folder/'ogle_iii_lpv_ident.dat'
        if not table_path.is_file():
            with requests.get(OGLE_III_URL,timeout=45) as response:
                response.raise_for_status()
                raw=response.content
            parsed=parse_catalog(raw)
            if len(parsed[0])!=91_995:
                raise ValueError('Incomplete official OGLE-III LPV catalog')
            with NamedTemporaryFile(dir=folder,delete=False) as staged:
                staged.write(raw)
            Path(staged.name).replace(table_path)
        else:
            parsed=parse_catalog(table_path.read_bytes())
        ids,coords=parsed
        use=center.separation(coords)<=radius
        return [Table(dict(Star=np.asarray(ids)[use], RAJ2000=coords.ra.deg[use], DEJ2000=coords.dec.deg[use]))]

    def request(key, source):
        file = folder / f'{patch}_{key}.json'
        if file.is_file():
            info = json.loads(file.read_text())
            if (info['status']=='queried' and info.get('queue_sha256')==queue_hash
                    and all(sha(folder/table['file'])==table['sha256'] for table in info['tables'])):
                return key,info
        errors=[]
        mirrors = ('vizier.idia.ac.za','vizier.cds.unistra.fr','vizier.cfa.harvard.edu')
        if key.startswith('gaia_dr3'):
            mirrors=('gea.esac.esa.int',*mirrors)
        elif key=='ogle_iii_lpv':
            mirrors=('ftp.astrouw.edu.pl',*mirrors)
        for host in mirrors:
            try:
                if host=='gea.esac.esa.int':
                    response=gaia_table(key)
                elif host=='ftp.astrouw.edu.pl':
                    response=ogle_table()
                else:
                    service=Vizier(columns=['**','+_r'],row_limit=-1,vizier_server=host,timeout=25)
                    response=service.query_region(center,radius=radius,catalog=source)
                tables=[]
                for i,table in enumerate(response):
                    pos=catalog_coordinates(table)
                    if len(pos) and np.max(center.separation(pos).arcsec)>radius.to_value(u.arcsec)+3:
                        raise ValueError('Catalog objects exceed the requested region')
                    name=f'{patch}_{key}_{i}.ecsv'
                    with NamedTemporaryFile(dir=folder,mode='w',delete=False) as temporary:
                        out=StringIO()
                        table.write(out,format='ascii.ecsv')
                        temporary.write(out.getvalue())
                    Path(temporary.name).replace(folder/name)
                    tables.append(dict(file=name, rows=len(table), sha256=sha(folder/name,retries=5)))
                info=dict(status='queried',source=source,host=host,tables=tables,errors=errors,
                          queue_sha256=queue_hash,cone_deg=[center.ra.deg,center.dec.deg],
                          radius_arcsec=radius.to_value(u.arcsec))
                write_json(file,info)
                return key,info
            except Exception as exc:
                errors.append(dict(host=host,error=type(exc).__name__))
        info=dict(status='unavailable',source=source,errors=errors,queue_sha256=queue_hash)
        write_json(file,info)
        return key,info

    queue=output/'candidate_queue.json'
    candidates=json.loads(queue.read_text())
    folder=output/'catalogs'
    folder.mkdir(exist_ok=True)
    for patch in patches or PATCHES:
        targets=[row for row in candidates if row['patch']==patch]
        if not targets:
            continue
        queue_hash=hashlib.sha256(json.dumps(targets,sort_keys=True).encode()).hexdigest()
        positions=SkyCoord([row['ra_deg'] for row in targets],[row['dec_deg'] for row in targets],unit=u.deg)
        center=SkyCoord(float(np.mean(positions.ra.deg)),float(np.mean(positions.dec.deg)),unit=u.deg)
        radius=(float(np.max(center.separation(positions).arcsec))+4)*u.arcsec
        with ThreadPoolExecutor(max_workers=2) as workers:
            futures={key:workers.submit(request,key,source) for key,source in REMOTE.items()}
            for key,future in futures.items():
                _,result=future.result()
                record('query_published_catalogs','succeeded',patch=patch,catalog=key,result=result)


def catalog_matches(targets, output, patch, *, reuse_cones=False):
    from astropy.table import Table

    if not targets:
        return {}
    positions=SkyCoord([row['ra_deg'] for row in targets],[row['dec_deg'] for row in targets],unit=u.deg)
    matches={row['source']:[] for row in targets}
    coverage={}
    archive=Path('/data/ogle-lmc')
    for file in sorted(archive.glob('*-ident.dat')):
        ids,coordinates=parse_catalog(file.read_bytes())
        idx,dist,_=positions.match_to_catalog_sky(coordinates)
        coverage['ogle_iv_'+file.stem]=dict(status='queried',sha256=sha(file),rows=len(ids))
        for j in np.flatnonzero(dist.arcsec<=2):
            matches[targets[j]['source']].append(dict(catalog='ogle_iv_'+file.stem,
                identifier=ids[idx[j]], separation_arcsec=float(dist[j].arcsec), variable_catalog=True))
    folder=output/'catalogs'
    queue_hash=hashlib.sha256(json.dumps(targets,sort_keys=True).encode()).hexdigest()
    for key in REMOTE:
        file=folder/f'{patch}_{key}.json'
        if not file.is_file():
            coverage[key]=dict(status='pending')
            continue
        info=json.loads(file.read_text())
        if info.get('queue_sha256')!=queue_hash and not reuse_cones:
            coverage[key]=dict(status='stale')
            continue
        coverage[key]=info
        within = np.ones(len(targets), dtype=bool)
        if reuse_cones:
            within[:] = False
            if 'cone_deg' in info and info['status']=='queried':
                center = SkyCoord(*info['cone_deg'], unit=u.deg)
                within = center.separation(positions).arcsec + 2 <= info['radius_arcsec']
            coverage[key] = dict(info, within=within)
        for item in info.get('tables',[]):
            cached=folder/item['file']
            if sha(cached)!=item['sha256']:
                raise ValueError(f'Catalog checksum mismatch for {cached.name}')
            table=Table.read(cached,format='ascii.ecsv')
            if not len(table):
                continue
            coordinates=catalog_coordinates(table)
            best,dist,_=positions.match_to_catalog_sky(coordinates)
            name=next((n for n in ('Source','EROS-ID','Star','MACHO','OGLE','ID','Name') if n in table.colnames),None)
            for j in np.flatnonzero((dist.arcsec<=2)&within):
                matches[targets[j]['source']].append(dict(catalog=key, identifier=str(table[name][best[j]])
                    if name else None,separation_arcsec=float(dist[j].arcsec),variable_catalog=key!='gaia_dr3_sources'))
    return {row['source']:dict(matches=matches[row['source']],coverage={
        key:('outside_cached_cone' if 'within' in item and item['status']=='queried'
             and not item['within'][j] else item['status'])
        for key,item in coverage.items()}) for j,row in enumerate(targets)}


def native_scene(frame, xy, model, target):
    if not np.isfinite(xy).all():
        return None
    x,y=np.rint(xy[0]).astype(int)
    image,error,_,mask,_=frame
    if not (10<=x<image.shape[1]-10 and 10<=y<image.shape[0]-10):
        return None
    yy,xx=np.mgrid[y-10:y+11,x-10:x+11]
    good=~mask[yy,xx]
    if good.sum()<300 or not good[np.hypot(xx-xy[0,0],yy-xy[0,1])<=2.5].all():
        return None
    sources=[]
    centroid_columns=[]
    for px,py in xy:
        prof=np.maximum(model.evaluate(xx,yy,1.,px,py),0.)
        if prof.sum()<=0:
            return None
        sources.append(prof[good]/prof.sum())
        for dx,dy in ((.1,0.),(0.,.1)):
            a=np.maximum(model.evaluate(xx,yy,1.,px+dx,py+dy),0.)
            b=np.maximum(model.evaluate(xx,yy,1.,px-dx,py-dy),0.)
            centroid_columns.append((a[good]/max(1e-15,a.sum())-b[good]/max(1e-15,b.sum()))/.2)
    data=image[yy[good],xx[good]]
    sigma=error[yy[good],xx[good]]
    sky=np.column_stack((np.ones(len(data)),(xx[good]-x)/10,(yy[good]-y)/10))
    design=np.column_stack((*sources,sky))/sigma[:,None]
    if np.linalg.cond(design)>1e5:
        return None
    covariance=np.linalg.pinv(design.T@design)
    rate,_,_,_=np.linalg.lstsq(design,data/sigma,rcond=None)
    residual = data/sigma-design@rate
    reduced=float(residual@residual/(len(data)-len(rate)))
    # Independent checkerboard fits ensure that both sets of pixels support the localization.
    rates=[]
    for group in (((xx+yy)[good]%2)==0, ((xx+yy)[good]%2)==1):
        subset=design[group]
        coef=np.linalg.lstsq(subset,(data/sigma)[group],rcond=None)[0]
        rates.append(coef[:len(xy)].tolist())
    with_centroids=np.column_stack((design,np.column_stack(centroid_columns)/sigma[:,None]))
    centroid=np.full((len(xy),2),np.nan)
    centroid_error=centroid.copy()
    if np.linalg.cond(with_centroids)<1e5:
        fitted=np.linalg.lstsq(with_centroids,data/sigma,rcond=None)[0]
        expanded_covariance=np.linalg.pinv(with_centroids.T@with_centroids)
        denominators=fitted[:len(xy)]
        reliable=denominators>3*np.sqrt(np.diag(expanded_covariance)[:len(xy)])
        centroid[reliable]=fitted[len(design[0]):].reshape(len(xy),2)[reliable]/denominators[reliable,None]
        centroid_error[reliable]=(np.sqrt(np.diag(expanded_covariance)[len(design[0]):]).reshape(len(xy),2)[reliable]
                                  *np.sqrt(max(1,reduced))/denominators[reliable,None])
    return dict(source=target, rates=rate[:len(xy)].tolist(),
                errors=(np.sqrt(np.diag(covariance)[:len(xy)])*np.sqrt(max(1,reduced))).tolist(),
                reduced_chi2=reduced, checkerboards=rates, centroid=centroid, centroid_error=centroid_error)


def centroid_check(high,low,direction):
    if not high or not low:
        return dict(status='centroid_unresolved')
    has_neighbor=direction is not None
    estimates=[]
    for group in (high,low):
        shifts=[]
        for frame in group:
            delta=frame['centroid'][0]
            sigma=frame['centroid_error'][0]
            if has_neighbor:
                delta=delta-frame['centroid'][1]
                sigma=np.hypot(sigma,frame['centroid_error'][1])
            if np.isfinite(delta).all() and np.isfinite(sigma).all() and (abs(delta)<1).all():
                shifts.append((delta,sigma))
        if len(shifts)<3:
            return dict(status='centroid_unresolved')
        value,formal=np.asarray(shifts).transpose(1,0,2)
        estimates.append((np.median(value,axis=0),
                          np.sqrt(np.maximum(np.var(value,axis=0,ddof=1),np.mean(formal**2,axis=0))/len(value))))
    delta=estimates[0][0]-estimates[1][0]
    sig=np.hypot(estimates[0][1],estimates[1][1])
    shift=float(delta@direction) if has_neighbor else float(np.linalg.norm(delta))
    shift_sig=float(np.linalg.norm(sig*direction)) if has_neighbor else float(np.linalg.norm(sig))
    return dict(status='centroid_shift' if shift>3*shift_sig else 'centroid_consistent',
                relative_to_neighbor=has_neighbor, shift_xy_px=delta.tolist(), uncertainty_xy_px=sig.tolist(),
                shift_toward_neighbor_px=shift if has_neighbor else None)


def q_lookup(targets,output):
    import asdf
    from kepler_overlap_cutouts import apertures, nominal_margins, patch_margin
    from roman_lmc_discovery_archive import BANDS

    coverage_file=output/'q_1272_coverage.json'
    if not coverage_file.is_file():
        return {row['source']:dict(status='dataset_q_headers_pending') for row in targets}
    verified=json.loads(coverage_file.read_text())['bands']
    centers=np.array([(r['ra_deg'],r['dec_deg']) for r in targets]).T
    results={r['source']:dict(status='target_1272_headers_checked',bands={band:[] for band in BANDS}) for r in targets}
    for band,coverage in verified.items():
        for item in coverage['verified']:
            path=output/'q-headers'/item['product']
            if sha(path)!=item['header_sha256']:
                raise ValueError('Dataset Q lookup header checksum mismatch')
            with asdf.open(path,lazy_load=True) as saved:
                margin=patch_margin(saved['roman']['meta']['wcs'],centers)
            for i in np.flatnonzero(margin>15):
                results[targets[i]['source']]['bands'][band].append(item['product'])
    official=Path('/metadata/visits_Q.csv')
    siaf=Path('/siaf.xml')
    if official.is_file() and siaf.is_file():
        counts={band:np.zeros(len(targets),dtype=int) for band in BANDS}
        detectors=apertures(siaf)
        center=np.mean(centers,axis=1)
        scale=3600*np.array([np.cos(np.deg2rad(center[1])),1.])
        grid=(centers.T-center)*scale
        with official.open(encoding='utf-8-sig') as source:
            for visit in csv.DictReader(source):
                if visit['car_execution']!='CAR-138' or visit['exposure_type']!='WFI_IMAGE':
                    continue
                margin=nominal_margins(visit,detectors,grid,sky_origin=center,sky_scale=scale).max(axis=0)
                for band in BANDS:
                    if band+'×' in visit['filters']:
                        counts[band]+=margin>-15
        for i,target in enumerate(targets):
            result=results[target['source']]
            nominal={band:int(count[i]) for band,count in counts.items()}
            taken=any(result['bands'].values())
            result.update(nominal_visit_counts=nominal,
                          status=('verified_detector_overlap' if taken else 'nominal_overlap_requires_wcs'
                                  if any(nominal.values()) else 'outside_nominal_footprint'))
    return results


def periodic_repeat(time,flux,error,result):
    period=result['period_hours']
    if period is None or result['ls_power']<.12:
        return dict(status='period_not_supported')
    good=np.isfinite(flux)&np.isfinite(error)&(error>0)
    valid=np.flatnonzero(good)
    segments=blocks(time[valid],.5)
    segment=valid[max(segments,key=lambda indices: np.ptp(time[valid[indices]]))]
    t=time[segment]
    f=flux[segment]
    e=error[segment]
    scale=np.median(f)
    if scale<=0:
        return dict(status='invalid_periodic_baseline')
    variance=np.maximum(e/scale,result['white_scatter'])
    phase=2*np.pi*(t-t[0])/period
    model=np.column_stack((np.sin(phase),np.cos(phase),np.ones(len(t))))
    evidence=[]
    for indices in np.array_split(np.arange(len(t)),2):
        if len(indices)<8 or np.ptp(t[indices])<.8*period:
            return dict(status='insufficient_split_coverage')
        matrix=model[indices]/variance[indices,None]
        amplitude=np.linalg.lstsq(matrix,(f[indices]/scale-1)/variance[indices],rcond=None)[0][:2]
        covariance=np.linalg.pinv(matrix.T@matrix)[:2,:2]
        significance=float(np.sqrt(amplitude@np.linalg.pinv(covariance)@amplitude))
        evidence.append((significance,float(np.arctan2(amplitude[1],amplitude[0])/(2*np.pi)),
                         float(np.linalg.norm(amplitude))))
    phase_gap=abs((evidence[0][1]-evidence[1][1]+.5)%1-.5)
    sustained=phase_gap<=.15 and min(row[0] for row in evidence)>=4
    return dict(status='split_period_supported' if sustained else 'split_period_unconfirmed',
                phase_difference_cycles=float(phase_gap),split_amps=[row[2] for row in evidence],
                split_significance=[row[0] for row in evidence])


def persistence_proxy(values,source,indices):
    """Look for a bright earlier footprint at the event's native detector pixels."""
    native=values['centers']
    bright=values['saturated'] | (values['brightness']>=10*values['brightness'][source])
    bright[source]=False
    covered, overlaps=0,[]
    for index in indices:
        if index<1 or values['time'][index]-values['time'][index-1]>.5:
            continue
        current=native[index,source]
        previous=native[index-1,bright]
        previous=previous[np.isfinite(previous).all(axis=1)]
        if not np.isfinite(current).all() or not len(previous):
            continue
        covered+=1
        if (np.linalg.norm(previous-current,axis=1)<3).any():
            overlaps.append(int(index))
    return dict(checked_preceding_visits=covered,bright_footprint_overlaps=overlaps,
                fraction=len(overlaps)/covered if covered else None)


def vet(output, record, patches=None):
    from collections import defaultdict
    from scipy.spatial import cKDTree
    from roman_lmc_discovery_pixels import inputs,load,save_npz

    queue = output/'candidate_queue.json'
    candidates=json.loads(queue.read_text())
    all_results=[]
    for patch in patches or PATCHES:
        selected=[row for row in candidates if row['patch']==patch]
        if not selected:
            continue
        match=catalog_matches(selected,output,patch)
        color_coverage=q_lookup(selected,output)
        manifest,rows,paths,name=inputs(Path('/data'),Path('/metadata'),patch)
        extraction=json.loads((output/f'{patch}_extraction.json').read_text())
        checkpoint=output/f'{patch}_pixels.npz'
        if sha(checkpoint)!=extraction['checkpoint_sha256'] or sha(manifest)!=extraction['manifest_sha256']:
            raise ValueError('Candidate vetting inputs changed after blind scoring')
        cache=output/f'{patch}_vet_checkpoint.json'
        cache_key=hashlib.sha256(json.dumps([selected,match,color_coverage,extraction,sha(Path(__file__))],
                                          sort_keys=True).encode()).hexdigest()
        if cache.is_file():
            previous=json.loads(cache.read_text())
            if previous['cache_key']==cache_key and all((output/file).is_file() and sha(output/file)==value
                                                       for file,value in previous['artifacts'].items()):
                all_results.extend(previous['candidates'])
                record('reuse_verified_candidate_vetting','succeeded',patch=patch,candidates=len(selected))
                continue
        with np.load(output/f'{patch}_pixels.npz',allow_pickle=False) as v:
            values={k:v[k] for k in ('xy','sky','brightness','fitted','flux','error','flags','factor','comparison_flags',
                                    'time','visit','utc','eligible','centers','saturated')}
        model=ImagePSF(values['fitted'],oversampling=4)
        tree=cKDTree(values['xy'])
        frame_tasks=defaultdict(list)
        scenes={}
        for row in selected:
            j=row['source']
            f=values['flux'][:,j]
            available=np.flatnonzero(np.isfinite(f))
            if row['detector']=='excursion' and row['event']['first'] is not None:
                first,last=(row['event'][key] for key in ('first','last'))
                event=np.arange(first,last+1)
                endpoints=available[(available>=first)&(available<=last)]
                event = endpoints[:8]
                lhs, rhs = available[available<first], available[available>last]
                lhs=lhs[values['time'][first]-values['time'][lhs]<.6][-4:]
                rhs=rhs[values['time'][rhs]-values['time'][last]<.6][:4]
                baseline=np.r_[lhs,rhs]
                sign=row['event']['sign']
                checked=np.arange(first,last+1)
            else:
                order=available[np.argsort(f[available])]
                event,baseline=order[-4:],order[:4]
                sign=1
                checked=event
            nearby=tree.query_ball_point(values['xy'][j],10)
            neighbors=sorted((idx for idx in nearby if idx!=j and
                              values['brightness'][idx]>=.015*values['brightness'][j]),
                             key=lambda idx:-values['brightness'][idx])[:5]
            scenes[j]=dict(event=event.tolist(),baseline=baseline.tolist(),sign=sign,neighbors=neighbors,
                           dq_fraction=float(np.mean(values['flags'][checked,j]!=0)),
                           common_mode_fraction=float(np.mean(values['comparison_flags'][checked,int(sign>0)]>.2)),
                           persistence=persistence_proxy(values,j,checked),
                           results={},stamps=[])
            for i in set(event)|set(baseline):
                frame_tasks[i].append(j)
        for count,(i,tasks) in enumerate(sorted(frame_tasks.items()),start=1):
            if sha(paths[i])!=rows[i]['cutout_sha256']:
                raise ValueError('Native vetting input checksum mismatch')
            frame,wcs,origin=load(paths[i],rows[i],name)
            # Reuse the exact forced positions used during the locked aperture run.
            xy=values['centers'][i]-origin
            needed=np.unique([k for j in tasks for k in (j,*scenes[j]['neighbors'])])
            missing=needed[~np.isfinite(xy[needed]).all(axis=1)]
            if len(missing):
                registered=np.flatnonzero(np.isfinite(xy).all(axis=1))[:32]
                model_xy=np.array(wcs.invert(*values['sky'][:,registered],with_bounding_box=False)).T-origin
                shift=np.nanmedian(xy[registered]-model_xy,axis=0)
                xy[missing]=np.array(wcs.invert(*values['sky'][:,missing],with_bounding_box=False)).T-origin+shift
            for j in tasks:
                model_fit=native_scene(frame,xy[[j,*scenes[j]['neighbors']]],model,j)
                if model_fit and np.isfinite(values['factor'][i]) and values['factor'][i]>0:
                    model_fit['scale']=float(values['factor'][i])
                    scenes[j]['results'][int(i)]=model_fit
                    x,y=np.rint(xy[j]).astype(int)
                    box=np.s_[y-10:y+11,x-10:x+11]
                    scenes[j]['stamps'].append((rows[i]['visit'],xy[j]+origin,origin+[x-10,y-10],
                                                *(np.array(array[box]) for array in frame[:3])))
            if count%15==0 or count==len(frame_tasks):
                record('candidate_native_visit_progress','succeeded',patch=patch,visits=count,
                       total_visits=len(frame_tasks),visit=rows[i]['visit'])
        lightcurves=output/'candidate_light_curves'
        lightcurves.mkdir(exist_ok=True)
        packets=output/'candidate_native_stamps'
        packets.mkdir(exist_ok=True)
        patch_results=[]
        for row in selected:
            j=row['source']
            scene=scenes[j]
            fitted=scene['results']
            high=[fitted[i] for i in scene['event'] if i in fitted]
            low=[fitted[i] for i in scene['baseline'] if i in fitted]
            localization=dict(status='insufficient_native_visits',event_visits=len(high),baseline_visits=len(low))
            direction=None
            if scene['neighbors']:
                link=values['xy'][scene['neighbors'][0]]-values['xy'][j]
                direction=link/np.linalg.norm(link)
            centroid=centroid_check(high,low,direction)
            if min(len(high),len(low))>=3:
                amps=[np.array([np.array(r['rates'])/r['scale'] for r in group]) for group in (high,low)]
                sigmas=[np.array([np.array(r['errors'])/r['scale'] for r in group]) for group in (high,low)]
                depth=(np.median(amps[0],axis=0)-np.median(amps[1],axis=0))*scene['sign']
                uncertainty=np.sqrt(sum(np.maximum(np.var(a,axis=0,ddof=1),np.mean(e**2,axis=0))/len(a)
                                        for a,e in zip(amps,sigmas,strict=True)))
                split=[np.array([np.array(r['checkerboards'])/r['scale'] for r in g]) for g in (high,low)]
                split_delta=(np.median(split[0],axis=0)-np.median(split[1],axis=0))*scene['sign']
                significance=np.divide(depth,uncertainty,out=np.zeros_like(depth),where=uncertainty>0)
                neighbors=abs(depth[1:])
                competing=bool(len(neighbors) and np.max(neighbors)>=.75*max(depth[0],0.))
                native_target=(significance[0]>=4 and not competing and np.all(split_delta[:,0]>0))
                localization.update(status='target_pixel_support' if native_target else 'unresolved_native_scene',
                    source_and_neighbor_delta=depth.tolist(),formal_and_epoch_error=uncertainty.tolist(),
                    significance=significance.tolist(),checkerboard_delta=split_delta.tolist(),
                    median_reduced_chi2=float(np.median([r['reduced_chi2'] for r in high+low])))
            catalogs=match[j]
            known=[m for m in catalogs['matches'] if m['variable_catalog']]
            covered=all(catalogs['coverage'].get(k)=='queried' for k in REMOTE)
            repeat=periodic_repeat(values['time'],values['flux'][:,j],values['error'][:,j],row)
            if scene['dq_fraction']>.30 or scene['common_mode_fraction']>.30:
                disposition='REJECTED_ARTIFACT'
            elif known:
                disposition='KNOWN_VARIABLE_ASSOCIATION'
            elif (scene['persistence']['fraction'] or 0.)>.30:
                disposition='PERSISTENCE_FOLLOWUP_NEEDED'
            elif localization['status']!='target_pixel_support' or centroid['status']!='centroid_consistent':
                disposition='UNRESOLVED_LOCALIZATION'
            elif not covered:
                disposition='CATALOG_VETTING_INCOMPLETE'
            elif repeat['status']!='split_period_supported':
                disposition='PENDING_INDEPENDENT_SIGNAL_REVIEW'
            elif color_coverage[j]['status']=='outside_nominal_footprint':
                disposition='NOVEL_CANDIDATE'
            else:
                disposition='PENDING_DATASET_Q_PHOTOMETRY'
            artifact=dict(dq_fraction=scene['dq_fraction'],common_mode_epoch_fraction=scene['common_mode_fraction'],
                          preceding_bright_footprint=scene['persistence'])
            csv_output(lightcurves/f'{patch}_{j}.csv', [
                dict(visit=str(v),utc_epoch_seconds=float(values['utc'][i]),flux=float(values['flux'][i,j]),
                     error=float(values['error'][i,j]),dq=int(values['flags'][i,j])) for i,v in enumerate(values['visit'])],fields=['visit','utc_epoch_seconds','flux','error','dq'])
            stamp_path=None
            if scene['stamps']:
                keys=('visit','native_center','native_origin','background_subtracted_rate','err','dq')
                name=f'{patch}_{j}.npz'
                save_npz(packets/name,**{k:np.asarray(v) for k,v in zip(keys,zip(*scene['stamps'],strict=True),strict=True)})
                stamp_path=f'candidate_native_stamps/{name}'
            patch_results.append(dict(row,disposition=disposition,catalogs=catalogs,localization=localization,
                                    centroid=centroid,repeat=repeat,artifacts=artifact,dataset_q=color_coverage[j],
                                    evidence=f'candidate_light_curves/{patch}_{j}.csv',native_stamps=stamp_path))
        all_results.extend(patch_results)
        artifacts={file:sha(output/file,retries=5) for row in patch_results
                   for file in (row['evidence'],row['native_stamps']) if file is not None}
        write_json(cache,dict(cache_key=cache_key,candidates=patch_results,artifacts=artifacts))
        record('native_pixel_and_catalog_vetting','succeeded',patch=patch,candidates=len(selected),
               visit_stamps=len(frame_tasks))
    with checkpoint_transaction(output/'progress.sqlite3') as db:
        db.execute('''CREATE TABLE IF NOT EXISTS dispositions (
            patch TEXT, source INTEGER, disposition TEXT, payload TEXT, PRIMARY KEY(patch,source))''')
        db.execute('DELETE FROM dispositions')
        db.executemany('INSERT OR REPLACE INTO dispositions VALUES(?,?,?,?)',[
            (r['patch'],r['source'],r['disposition'],json.dumps(r,allow_nan=False)) for r in all_results])
    fields=['patch','source','ra_deg','dec_deg','detector','score','disposition','evidence','native_stamps']
    csv_output(output/'candidate_summary.csv',[{k:r[k] for k in fields} for r in all_results],fields=fields)
    control_report={}
    with checkpoint_transaction(output/'progress.sqlite3') as db:
        for patch in patches or PATCHES:
            searched,raw,unvetted,remaining = db.execute('''SELECT COUNT(*),
                COALESCE(SUM(s.alert),0),
                COALESCE(SUM(s.alert AND d.disposition IS NULL),0),
                COALESCE(SUM(s.alert AND COALESCE(d.disposition,'')!='REJECTED_ARTIFACT'),0)
                FROM scores s LEFT JOIN dispositions d USING (patch, source)
                WHERE s.patch=? AND s.control=1 AND s.score IS NOT NULL''',(patch,)).fetchone()
            control_report[patch]=dict(searched=searched,raw_alerts=raw,alert_vetting_pending=unvetted,
                     retained_including_known_variable_associations=remaining,
                     retained_upper_95=float(beta.ppf(.95,remaining+1,searched-remaining))
                       if searched and remaining<searched else 1.)
    write_json(output/'candidate_vetting.json',dict(queue_sha256=sha(queue),
                 dispositions=dict(Counter(row['disposition'] for row in all_results)),
                 controls=control_report,candidates=all_results))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('search','catalogs','vet'))
    parser.add_argument('--include-fresh',action='store_true')
    args=parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    output=Path('/output')
    task={'search':search,'catalogs':remote_catalogs,'vet':vet}[args.stage]
    with progress_run(output/'progress.sqlite3','lmc_m_'+args.stage) as record:
        with resource_log(output/f'm_{args.stage}_resources.csv',working_set_guard=True) as metrics:
            task(output,record,(*PATCHES,FRESH) if args.include_fresh else PATCHES)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
