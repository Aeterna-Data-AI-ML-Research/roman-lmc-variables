"""Preserve reproducible live two-arcsecond catalog cones for the Roman LMC repeats."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import io
from pathlib import Path

from astropy import units as u
from astropy.coordinates import SkyCoord
import requests

from expanded_sample import write_json
from roman_lmc_repeat_controls import read_repeats
from validate_source import csv_output

RADIUS = 2/3600
VIZIER = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
OGLE_III = ('J/AcA/59/239','J/AcA/61/103','J/AcA/60/1','J/AcA/59/1','J/AcA/58/163',
            'J/AcA/58/293','J/AcA/60/179','J/AcA/59/335')
VIZIER_TABLES = (*OGLE_III,'B/vsx/vsx','II/366/catv2021','II/375/vmc_dr6')
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
OGLE = 'https://skvo.science.upjs.sk/tap/sync'
SIMBAD = ('https://simbad.cds.unistra.fr/simbad/sim-tap/sync',
          'https://simbad.cfa.harvard.edu/simbad/sim-tap/sync')
VSX = 'https://vsx.aavso.org/index.php'


def key(row):
    return f'{row["patch"]}-{row["source"]}'


def fetch(url, params, destination):
    response = requests.get(url,params=params,timeout=24,
                            headers={'User-Agent':'Roman-LMC research crossmatch'})
    response.raise_for_status()
    body = response.text
    write_json(destination,dict(request=response.url,status=response.status_code,body=body))
    return body


def separation(lead,ra,dec):
    original = SkyCoord(lead['ra_deg'],lead['dec_deg'],unit=u.deg)
    return float(original.separation(SkyCoord(float(ra),float(dec),unit=u.deg)).arcsec)


def vizier_cone(lead, destination):
    params = {'-source':','.join(VIZIER_TABLES),'-c':f'{lead["ra_deg"]:.9f} {lead["dec_deg"]:+.9f}','-c.rs':'2',
              '-out.max':'200','-out.add':'_r,_RAJ2000,_DEJ2000','-out':'**'}
    body = fetch(VIZIER,params,destination/f'{key(lead)}-vizier.json')
    tables, data = {}, defaultdict(list)
    name = None
    for line in body.splitlines():
        if line.startswith('#Name: '):
            name = line.removeprefix('#Name: ')
            tables[name] = True
        elif line and not line.startswith('#') and name:
            data[name].append(line)
    result = {}
    for catalog in VIZIER_TABLES:
        present = [name for name in tables if name==catalog or name.startswith(catalog+'/')]
        matches = []
        for name in present:
            if not data[name]:
                continue
            for row in csv.DictReader(data[name],delimiter='\t'):
                try:
                    angular = separation(lead,row['_RAJ2000'],row['_DEJ2000'])
                except (KeyError,ValueError):
                    continue
                if angular <= 2.0001:
                    matches.append(dict(table=name,separation_arcsec=angular,columns={k:v.strip() for k,v in row.items()}))
        result[catalog] = dict(status='queried' if present and 'QUERY_STATUS=OVERFLOW' not in body else 'incomplete',matches=matches)
    return result


def tap_query(catalog, target, destination, leads):
    if catalog=='gaia_dr3':
        table = ('gaiadr3.gaia_source AS a LEFT OUTER JOIN gaiadr3.vari_summary AS v '
                 'ON a.source_id=v.source_id')
        columns = ('a.source_id,a.ra,a.dec,a.pmra,a.pmdec,a.phot_g_mean_mag,a.phot_variable_flag,'
                   'v.source_id AS vari_summary_id')
        coords = 'a.ra,a.dec'
    elif catalog=='ogle_ocs':
        table = 'ogle.objects_all AS a'
        columns = ('a.object_id,a.raj2000 AS ra,a.dej2000 AS dec,a.ogle_vartype,a.subtype,a.period,'
                   'a.ampl_i,a.ssa_collection,a.ssa_reference,a.vsx')
        coords = 'a.raj2000,a.dej2000'
    else:
        table = 'basic AS a LEFT OUTER JOIN ids AS x ON a.oid=x.oidref'
        columns = 'a.main_id,a.ra,a.dec,a.otype,a.coo_bibcode,x.ids'
        coords = 'a.ra,a.dec'
    circles = [f"1=CONTAINS(POINT('ICRS',{coords}),CIRCLE('ICRS',{r['ra_deg']:.9f},"
               f"{r['dec_deg']:.9f},{RADIUS:.12f}))" for r in leads]
    params = dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',
                  QUERY=f'SELECT {columns} FROM {table} WHERE '+' OR '.join(circles))
    result = fetch(target,params,destination/f'{catalog}-{target.split("/")[2]}.json')
    table = csv.DictReader(io.StringIO(result))
    if table.fieldnames is None or not {'ra','dec'}.issubset({s.lower() for s in table.fieldnames}):
        raise ValueError('TAP did not return the coordinate columns')
    matches = {key(r):[] for r in leads}
    for row in table:
        values = {k.lower():v for k,v in row.items()}
        for lead in leads:
            distance = separation(lead,values['ra'],values['dec'])
            if distance <= 2.0001:
                matches[key(lead)].append(dict(separation_arcsec=distance,columns=values))
    return matches


def official_vsx(lead,destination):
    body = fetch(VSX,dict(view='api.list',ra=f'{lead["ra_deg"]:.9f}',dec=f'{lead["dec_deg"]:.9f}',
                          radius=f'{RADIUS:.12f}',format='xml'),destination/f'{key(lead)}-aavso.json')
    from xml.etree import ElementTree
    root = ElementTree.fromstring(body)
    if 'VSXObject' not in root.tag:
        raise ValueError(f'Unrecognized VSX response root {root.tag}')
    return [{item.tag.rsplit('}',1)[-1]:item.text for item in row} for row in root
            if row.tag.rsplit('}',1)[-1] in ('VSXObject','Object')]


def run(work, analysis, archive, record):
    leads,_ = read_repeats(archive)
    destination = analysis/'catalog_responses'
    destination.mkdir(exist_ok=True)
    queries = {}

    def run_tap(name, hosts):
        failures = []
        for host in hosts:
            try:
                return name,dict(status='queried',endpoint=host,matches=tap_query(name,host,destination,leads),failures=failures)
            except (requests.RequestException,ValueError) as exc:
                failures.append(dict(host=host,error=str(exc)[:450]))
        return name,dict(status='unavailable',matches={},failures=failures)

    def run_target(lead):
        for fn, name in ((vizier_cone,'vizier'),(official_vsx,'aavso_vsx')):
            try:
                result = dict(status='queried',results=fn(lead,destination))
            except (requests.RequestException,ValueError,SyntaxError) as exc:
                result = dict(status='unavailable',error=str(exc)[:450])
            yield name,f'{key(lead)}',result

    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = [pool.submit(run_tap,name,hosts) for name,hosts in
                [('gaia_dr3',[GAIA]),('ogle_ocs',[OGLE]),('simbad',SIMBAD)]]
        individual = [pool.submit(lambda r:list(run_target(r)),lead) for lead in leads]
        for job in jobs:
            name,result = job.result()
            queries[name] = result
            record('live_catalog_tap','succeeded',catalog=name,availability=result['status'],result=result)
        grouped = defaultdict(dict)
        for job in individual:
            for name,lead,result in job.result():
                grouped[name][lead] = result
                record('live_catalog_cone','succeeded',catalog=name,lead=lead,availability=result['status'],result=result)
        queries.update(grouped)
    summary = []
    for lead in leads:
        tag = key(lead)
        for name in ('gaia_dr3','ogle_ocs','simbad'):
            q = queries[name]
            matches = q['matches'].get(tag,[])
            summary.append(dict(lead=tag,catalog=name,status=q['status'],matches=len(matches)))
            if name=='gaia_dr3':
                summary.append(dict(lead=tag,catalog='gaia_dr3_vari_summary',status=q['status'],
                                    matches=sum(bool(m['columns']['vari_summary_id']) for m in matches)))
        for table_name in VIZIER_TABLES:
            result = queries['vizier'][tag].get('results',{}).get(table_name,{'status':'unavailable','matches':[]})
            summary.append(dict(lead=tag,catalog=table_name,status=result['status'],matches=len(result['matches'])))
        result = queries['aavso_vsx'][tag]
        summary.append(dict(lead=tag,catalog='aavso_vsx',status=result['status'],matches=len(result.get('results',[]))))
    csv_output(analysis/'live_catalog_summary.csv',summary)
    return dict(radius_arcsec=2.,targets=leads,availability=dict(Counter(x['status'] for x in summary)),queries=queries)
