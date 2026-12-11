"""Catalog and footprint checks for six WFI09 variability leads."""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import io
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy import units as u
import numpy as np
import requests

from catalog_match import parse_catalog
from expanded_sample import write_json
from kepler_overlap_cutouts import apertures, nominal_margins
from progress import progress_run
from real_photometry import resource_log
from roman_lmc_confirmation import archived, dataset_clock
from roman_lmc_discovery_archive import BANDS
from roman_lmc_followup_pixels import csv_rows
from roman_lmc_offline_refinement import archive_results
from roman_lmc_repeat_catalogs import GAIA,OGLE,VIZIER,fetch,separation,tap_query

WORK = Path('/night')
OUT = Path('/reported')
ORIGINAL = Path('/original')
FOLLOWUP = Path('/followup')
LEADS = (243430,205451,193737,212287,184508,180283)
VIZIER_CATALOGS = {'macho_variables':'II/247','macho_binaries':'J/ApJ/663/249',
                   'eros2_variables':'J/A+A/566/A43','vista_vmc':'II/375/vmc_dr6'}
ECL = 'https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/ident.dat'


def target_rows():
    lock = json.loads(archived(ORIGINAL/'holdout_freeze.json').read_text())
    stars = {s['source']:s for s in lock['stars']}
    dev = csv_rows(archived(FOLLOWUP/'development_trials.csv'))
    fresh = csv_rows(archived(FOLLOWUP/'fresh_trials.csv'))
    published = {int(r['source']):r for r in csv_rows(archived(FOLLOWUP/'alert_period_evidence.csv'))}
    result = []
    for source in LEADS:
        s = stars[source]
        trial = next(r for r in [*dev,*fresh] if int(r['source'])==source and r['arm']=='wcs')
        ra,dec = s['sky_deg'][0]
        evidence = published.get(source,{})
        period = float(evidence['exploratory_sine_period_hours']) if (
            source in (212287,184508) and evidence.get('exploratory_sine_period_hours')) else float(trial['period'])
        result.append(dict(s,ra_deg=ra,dec_deg=dec,period=period,
                           best_box_period=float(trial['period']),duration_minutes=float(trial['duration_minutes']),
                           epoch=float(trial['epoch']),raw_alert=trial['raw_alert']=='True'))
    return result


def catalogs(targets,record):
    destination = WORK/'catalog_receipts'
    destination.mkdir(exist_ok=True)
    sky=SkyCoord([r['ra_deg'] for r in targets],[r['dec_deg'] for r in targets],unit=u.deg)

    def gaia():
        fields = ('a.source_id,a.ra,a.dec,a.parallax,a.parallax_error,a.pmra,a.pmdec,'
                  'a.pmra_error,a.pmdec_error,a.bp_rp,a.ruwe,a.phot_g_mean_mag,'
                  'a.phot_variable_flag,v.source_id AS vari_summary_id')
        predicates = [f"1=CONTAINS(POINT('ICRS',a.ra,a.dec),CIRCLE('ICRS',{r['ra_deg']:.9f},"
                      f"{r['dec_deg']:.9f},0.001388889))" for r in targets]
        query = (f'SELECT {fields} FROM gaiadr3.gaia_source AS a LEFT OUTER JOIN '
                 'gaiadr3.vari_summary AS v ON a.source_id=v.source_id WHERE '+' OR '.join(predicates))
        body=fetch(GAIA,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),destination/'gaia_dr3_full.json')
        rows=list(csv.DictReader(io.StringIO(body)))
        result={str(r['source']):[] for r in targets}
        for s in rows:
            ra,dec=float(s['ra']),float(s['dec'])
            dec+=float(s.get('pmdec') or 0)*10.9/3600000
            ra+=float(s.get('pmra') or 0)*10.9/(3600000*np.cos(np.radians(dec)))
            for r in targets:
                distance=separation(r,ra,dec)
                if distance<=2.:
                    result[str(r['source'])].append(dict(s,separation_arcsec=distance))
        return result

    def eclipsers():
        response=requests.get(ECL,timeout=(12,45))
        response.raise_for_status()
        ids,coords=parse_catalog(response.content)
        if len(ids)<40000:
            raise ValueError('Incomplete LMC binary census')
        i,d,_=sky.match_to_catalog_sky(coords)
        r={str(t['source']):dict(nearest=ids[j],separation_arcsec=float(s.arcsec),match=bool(s.arcsec<=2.))
           for t,j,s in zip(targets,i,d,strict=True)}
        write_json(destination/'ogle_iv_ecl.json',dict(url=ECL,rows=len(ids),nearest=r))
        return r

    def vizier(target):
        params={'-source':','.join(VIZIER_CATALOGS.values()),'-c':f'{target["ra_deg"]} {target["dec_deg"]}',
                '-c.rs':2.,'-out.max':200,'-out.add':'_r,_RAJ2000,_DEJ2000','-out':'**'}
        body=fetch(VIZIER,params,destination/f'vizier-{target["source"]}.json')
        if '<html' in body[:500].lower() or '#Error' in body or 'QUERY_STATUS=OVERFLOW' in body:
            raise ValueError('VizieR returned incomplete coverage')
        table,rows=None,defaultdict(list)
        for line in body.splitlines():
            if line.startswith('#Name: '):
                table=line.removeprefix('#Name: ').strip()
            elif table and line and not line.startswith('#'):
                rows[table].append(line)
        parsed={key:[] for key in VIZIER_CATALOGS}
        for table,lines in rows.items():
            for key,resource in VIZIER_CATALOGS.items():
                if table==resource or table.startswith(resource+'/'):
                    for row in csv.DictReader(lines,delimiter='\t'):
                        try:
                            dist=separation(target,row['_RAJ2000'],row['_DEJ2000'])
                        except (ValueError,KeyError,TypeError):
                            continue
                        if dist<=2.0001:
                            parsed[key].append(dict(table=table,separation_arcsec=dist,fields=row))
        return parsed

    def save(label, call):
        try:
            return dict(status='queried',result=call())
        except (OSError,ValueError,requests.RequestException) as exc:
            return dict(status='unavailable',error=type(exc).__name__,service=label)

    with ThreadPoolExecutor(max_workers=6) as pool:
        jobs = {name:pool.submit(save,name,call) for name,call in (
            ('gaia_dr3',gaia),('ogle_iv_ecl',eclipsers),
            ('ogle_ocvs_all',lambda:tap_query('ogle_ocs',OGLE,destination,targets)))}
        for target in targets:
            name=f'vizier_{target["source"]}'
            jobs[name]=pool.submit(save,name,lambda s=target:vizier(s))
        result={name:future.result() for name,future in jobs.items()}
    write_json(WORK/'lead_catalogs.json',result)
    record('exact_catalog_queries','succeeded',coverage={k:v['status'] for k,v in result.items()})
    return result


def footprint_plan(targets,record):
    meta=Path('/metadata')
    detectors=apertures(Path('/siaf.xml'))
    names=tuple(detectors)
    points=np.array([[r['ra_deg'],r['dec_deg']] for r in targets])
    origin=points.mean(axis=0)
    scale=np.array([3600*np.cos(np.radians(origin[1])),3600.])
    xy=(points-origin)*scale
    clock=dataset_clock(meta)
    original=json.loads(archived(ORIGINAL/'holdout_freeze.json').read_text())
    used={r['visit'] for r in original['visits']}
    result=defaultdict(list)
    for visit,row in clock.items():
        if visit in used:
            continue
        margins=nominal_margins(row,detectors,xy,sky_origin=origin,sky_scale=scale)
        for i,s in enumerate(targets):
            for det in np.flatnonzero(margins[:,i]>=-15):
                r=dict(visit=visit,block=row['block'],utc=row['start_utc'],detector=names[det],
                       margin_arcsec=float(margins[det,i]))
                result[str(s['source'])].append(r)
    q=defaultdict(list)
    with (meta/'visits_Q.csv').open(encoding='utf-8-sig') as stream:
        for row in csv.DictReader(stream):
            if row['exposure_type']!='WFI_IMAGE' or not row['visit_id'].startswith('01006'):
                continue
            margins=nominal_margins(row,detectors,xy,sky_origin=origin,sky_scale=scale)
            for i,s in enumerate(targets):
                for det in np.flatnonzero(margins[:,i]>=-15):
                    for band in BANDS:
                        if band+'×' in row['filters']:
                            q[str(s['source'])].append(dict(visit=row['visit_id'],detector=names[det],filter=band,
                                                           margin_arcsec=float(margins[det,i])))
    count=Counter(r['block'] for k,r in clock.items() if k not in used)
    summary={str(s['source']):dict(m_by_block=dict(Counter(r['block'] for r in result[str(s['source'])])),
              m_wfi09_by_block=dict(Counter(r['block'] for r in result[str(s['source'])] if r['detector']=='WFI09')),
              q_band_counts=dict(Counter(r['filter'] for r in q[str(s['source'])]))) for s in targets}
    report=dict(targets=targets,unused_by_block=dict(count),nominal_m=dict(result),nominal_q=dict(q),summary=summary)
    write_json(WORK/'lead_footprints.json',report)
    record('lead_footprint_preflight','succeeded',unused=dict(count),coverage=summary)
    return summary


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('lead-plan','lead-data','q-dither','lead-fit'))
    stage=parser.parse_args().stage
    with progress_run(WORK/'progress.sqlite3',f'roman_phase_{stage}') as record:
        with resource_log(WORK/f'{stage}_resources.csv',working_set_guard=True) as resources:
            record(stage,'started')
            if stage=='lead-plan':
                targets=target_rows()
                footprint_plan(targets,record)
                catalogs(targets,record)
            else:
                from roman_lmc_phase_lead_data import run
                run(stage,record)
            record(stage,'succeeded')
        record('resources','succeeded',**resources)
    archive_results(WORK,OUT)


if __name__=='__main__':
    main()
