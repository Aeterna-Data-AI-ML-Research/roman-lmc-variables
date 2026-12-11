"""Audit correlated flux, detector positions, persistence flags and PSF shape proxies."""
from collections import Counter, defaultdict
import csv
import itertools
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from roman_datamodels.dqflags import pixel
from scipy.spatial.distance import pdist
from scipy.stats import fisher_exact, spearmanr

from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived, dataset_clock
from roman_lmc_discovery_search import persistence_proxy
from roman_lmc_repeat_controls import read_repeats
from validate_source import csv_output

DEV = 'wfi09-development'


def corr(x,y):
    both = np.isfinite(x)&np.isfinite(y)
    x,y = x[both],y[both]
    if len(x)<8 or not np.std(x) or not np.std(y):
        return dict(n=len(x),pearson=None,spearman=None)
    return dict(n=len(x),pearson=float(np.corrcoef(x,y)[0,1]),spearman=float(spearmanr(x,y).statistic))


def extremes(curve, n=3):
    valid = np.flatnonzero(np.isfinite(curve))
    order = valid[np.argsort(curve[valid],kind='stable')]
    return set(order[-n:]),set(order[:n])


def pairs(series, labels, visits):
    detail = []
    for i,j in itertools.combinations(range(len(labels)),2):
        a,b = series[:,i],series[:,j]
        shared = np.isfinite(a)&np.isfinite(b)
        left,right = extremes(np.where(shared,a,np.nan)),extremes(np.where(shared,b,np.nan))
        detail.append(dict(source_a=labels[i],source_b=labels[j],**corr(a,b),
                           same_high=int(len(left[0]&right[0])),same_low=int(len(left[1]&right[1])),
                           common_high_visits=' '.join(str(visits[k]) for k in sorted(left[0]&right[0])),
                           common_low_visits=' '.join(str(visits[k]) for k in sorted(left[1]&right[1])),
                           opposite=int(len(left[0]&right[1])+len(left[1]&right[0]))))
    high,low = (Counter(int(i) for j in range(series.shape[1]) for i in extremes(series[:,j])[k])
                for k in (0,1))
    return detail,dict(high=[(str(visits[i]),n) for i,n in high.most_common()],
                       low=[(str(visits[i]),n) for i,n in low.most_common()])


def write_matrix(path, detail, labels):
    matrix = {(r['source_a'],r['source_b']):r['pearson'] for r in detail}
    csv_output(path,[{'source':j,**{str(k):1. if j==k else matrix.get((min(j,k),max(j,k))) for k in labels}}
                     for j in labels])


def ensemble_trace(flux):
    baseline = np.array([np.median(x[np.isfinite(x)]) if np.isfinite(x).any() else np.nan for x in flux.T])
    normalized = flux / np.where(baseline>0,baseline,np.nan)-1
    return np.array([np.median(r[np.isfinite(r)]) if np.isfinite(r).sum()>=4 else np.nan for r in normalized])


def trend_comparison(v, ids, controls, patch, destination):
    family = v['flux'][:,ids]
    reference = [k for j in ids for k in controls[patch,j]]
    trace = ensemble_trace(v['flux'][:,reference])
    repeated = ensemble_trace(family)
    csv_output(destination,[dict(visit=str(visit),time_hours=float(v['time'][i]),
                                 repeat_trace=float(repeated[i]),control_trace=float(trace[i]),factor=float(v['factor'][i]))
                            for i,visit in enumerate(v['visit'])])
    adjacent = np.diff(v['time']) < .05
    df = np.where(adjacent[:,None],np.diff(family,axis=0),np.nan)
    derivatives,_ = pairs(df,ids,v['visit'][1:])
    rr = np.array([r['pearson'] for r in derivatives if r['pearson'] is not None])
    def count_strong(curves):
        count = 0
        for i,j in itertools.combinations(range(curves.shape[1]),2):
            a,b = curves[:,i],curves[:,j]
            good = np.isfinite(a)&np.isfinite(b)
            if good.sum()>=8 and np.std(a[good])>0 and np.std(b[good])>0:
                count += abs(np.corrcoef(a[good],b[good])[0,1])>=.8
        return int(count)
    rng = np.random.default_rng(1018)
    observed = count_strong(family)
    random = [count_strong(v['flux'][:,[rng.choice(controls[patch,j]) for j in ids]]) for _ in range(1000)]
    return dict(matched_control_trace_vs_repeat_trace=corr(trace,repeated),
                differential_factor_vs_repeat_trace=corr(v['factor'],repeated),
                per_star_vs_control_trace=[dict(source=j,**corr(v['flux'][:,j],trace)) for j in ids],
                first_difference_pair_median_abs_r=float(np.median(abs(rr))) if len(rr) else None,
                first_difference_pair_max_abs_r=float(abs(rr).max()) if len(rr) else None,
                strongly_correlated_pairs=observed,matched_draws_with_as_many=sum(x>=observed for x in random),
                matched_draws=len(random),first_difference_pairs=derivatives)


def independent_curves(archive, leads):
    curves = {}
    for row in leads:
        path = archive/'confirmation'/'targets'/f'{row["patch"]}-{row["source"]}_light_curve.csv'
        archived(path,archive/'confirmation'/'SHA256SUMS')
        with path.open() as stream:
            curves[row['source']] = {r['visit']:float(r['flux']) for r in csv.DictReader(stream) if r['usable']=='True'}
    visits = sorted({v for curve in curves.values() for v in curve})
    return visits,np.array([[curves[r['source']].get(visit,np.nan) for r in leads] for visit in visits])


def focus_proxy(v, candidate_ids):
    # Fractional core/wing power from unmodified detector stamps of bright, uncrowded reference stars.
    field = v['trials']
    usable = (v['ratio'][field]<.25)&(v['snr'][field]>=25)&~v['saturated'][field]
    field = field[usable]
    pix = v['stamps'][:,usable]
    centers = v['injection_centers'][:,usable]
    y,x = np.indices(pix.shape[-2:]); dx=x-centers[...,0,None,None]; dy=y-centers[...,1,None,None]
    obs = []
    for rad in (1.5,3.5):
        area = sum((dx+ox)**2+(dy+oy)**2<=rad**2 for ox in (-.33,0.,.33) for oy in (-.33,0.,.33))/9
        valid = ~np.any((pix[:,:,2]!=0)&(area>0),axis=(2,3))
        obs.append(np.where(valid,np.sum(np.where(area>0,pix[:,:,0],0.)*area,axis=(2,3)),np.nan))
    a,b = obs
    ratio = np.divide(a,b,out=np.full_like(a,np.nan),where=b>0)
    typical = np.array([np.median(col[np.isfinite(col)]) if np.isfinite(col).any() else np.nan for col in ratio.T])
    relative = (ratio-typical).astype(float)
    plane = np.column_stack((np.ones(len(field)),(v['xy'][field]-512)/512))
    target = np.column_stack((np.ones(len(candidate_ids)),(v['xy'][candidate_ids]-512)/512))
    fitted = np.full((len(relative),len(candidate_ids)),np.nan)
    for i,r in enumerate(relative):
        good = np.isfinite(r)
        if good.sum()>=6 and np.linalg.cond(plane[good])<30:
            fitted[i] = target@np.linalg.lstsq(plane[good],r[good],rcond=None)[0]
    return dict(reference_stars=len(field),plane_epochs=int(np.isfinite(fitted).any(axis=1).sum())),fitted


def position_metrics(xy):
    return np.r_[np.median(pdist(xy)),np.ptp(xy,axis=0),
                 [max(np.count_nonzero((x>=u)&(x<=u+16.)) for u in x) for x in xy.T]]


def detector_map(path, xy, positions, control):
    headers = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 690 620" role="img"><title>WFI09 detector positions</title>'
    chart = [headers,'<rect width="690" height="620" fill="white"/>',
             '<text x="65" y="29" font-size="19" font-family="sans-serif">WFI09 repeat locations in native detector pixels</text>',
             '<rect x="75" y="48" width="520" height="520" fill="#f8fafc" stroke="#344054"/>',
             '<text x="290" y="607" font-size="14" font-family="sans-serif">Detector x (pixels)</text>',
             '<text transform="translate(22 365) rotate(-90)" font-size="14" font-family="sans-serif">Detector y (pixels)</text>']
    def project(x,y):
        return 75+x*520/4088,568-y*520/4088
    for i in (0,1024,2048,3072,4088):
        x,y = project(i,i)
        chart.append(f'<path d="M{x:.2f} 48 V568 M75 {y:.2f} H595" stroke="#d9e0ea" fill="none"/>')
        chart.append(f'<text x="{x:.2f}" y="584" font-size="11" text-anchor="middle">{i}</text><text x="66" y="{y+4:.2f}" font-size="11" text-anchor="end">{i}</text>')
    for row in control:
        x,y = project(*xy[row])
        chart.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="1.6" fill="#99a7bb"/>')
    colors = {'wfi09-development':'#b32440','wfi09-holdout':'#265fbd','wfi09-fresh':'#217660'}
    for patch in colors:
        group = [r for r in positions if r['patch']==patch]
        group.sort(key=lambda row:-row['y_px'])
        label_y = -10
        for row in group:
            x,y = project(row['x_px'],row['y_px'])
            label_y = max(y-2,label_y+14)
            color = colors[patch]
            chart.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.0" fill="{color}"/><path d="M{x+4:.2f} {y:.2f} L{x+14:.2f} {label_y:.2f}" stroke="{color}"/><text x="{x+16:.2f}" y="{label_y+3:.2f}" font-size="11" fill="{color}" font-family="sans-serif">{row["source"]}</text>')
    chart.append('</svg>')
    with TemporaryDirectory(dir=path.parent) as tmp:
        recent = Path(tmp)/path.name
        recent.write_text('\n'.join(chart))
        recent.replace(path)


def run(work,analysis,archive,record):
    repeats,_ = read_repeats(archive)
    confirmed = json.loads(archived(archive/'confirmation'/'independent_report.json').read_text())['results']
    with (analysis/'matched_controls.csv').open() as stream:
        match = list(csv.DictReader(stream))
    controls = defaultdict(list)
    for row in match:
        controls[row['patch'],int(row['matched_source'])].append(int(row['source']))
    dev = sorted((r for r in repeats if r['patch']==DEV),key=lambda r:r['source'])
    ids = [r['source'] for r in dev]
    positions, spatial, stats = [], {}, []
    for patch in sorted({r['patch'] for r in repeats}):
        path = work/f'{patch}_pixels.npz'
        manifest = json.loads(archived(archive/f'{patch}_extraction.json').read_text())
        if sha(path)!=manifest['checkpoint_sha256']:
            raise ValueError(f'{patch}: changed photometry checkpoint')
        with np.load(path) as item:
            v = {k:item[k] for k in ('xy','centers','flux','factor','time','visit','brightness','flags','snr',
                                    'ratio','saturated','stamps','injection_centers','trials')}
        sources = sorted(r['source'] for r in repeats if r['patch']==patch)
        usable_ids = [k for j in sources for k in controls[patch,j]]
        used_ids = sorted(set(sources)|set(usable_ids))
        median = np.full(v['xy'].shape,np.nan)
        coords = v['centers'][:,used_ids]
        good = np.isfinite(coords).all(axis=2)
        for col,j in enumerate(used_ids):
            if good[:,col].any():
                median[j] = np.median(coords[good[:,col],col],axis=0)
        for j in sources:
            high,low = extremes(v['flux'][:,j])
            xx,yy = map(float,median[j]); flag = int(getattr(pixel,'PERSISTENCE',0))
            used = np.isfinite(v['flux'][:,j])
            local = dict(source=j,patch=patch,x_px=xx,y_px=yy,
                         persistence_bit=flag,flagged_discovery_visits=int(np.count_nonzero(v['flags'][used,j]&flag)),
                         persistence_proxy=persistence_proxy(v,j,sorted(high|low)))
            positions.append(local)
        if patch==DEV:
            development_xy = median
            development_controls = usable_ids
            dpairs,dpeaks = pairs(v['flux'][:,ids],ids,v['visit'])
            iv,independent = independent_curves(archive,dev)
            ipairs,ipeaks = pairs(independent,ids,iv)
            csv_output(analysis/'development_discovery_correlations.csv',dpairs)
            csv_output(analysis/'development_independent_correlations.csv',ipairs)
            write_matrix(analysis/'development_discovery_matrix.csv',dpairs,ids)
            write_matrix(analysis/'development_independent_matrix.csv',ipairs,ids)
            trends = trend_comparison(v,ids,controls,patch,analysis/'development_traces.csv')
            observed = position_metrics(median[ids]); rng=np.random.default_rng(1018)
            draws = np.array([position_metrics(median[[rng.choice(controls[patch,j]) for j in ids]]) for _ in range(1000)])
            probabilities = (1+np.r_[np.sum(draws[:,:3]<=observed[:3],axis=0),np.sum(draws[:,3:]>=observed[3:],axis=0)])/1001
            spatial = dict(metrics=['median_pair_distance_px','x_span_px','y_span_px','x_stripe_16px','y_stripe_16px'],
                           observed=observed.tolist(),matched_tail_probability=probabilities.tolist(),matched_draws=len(draws))
            focus,width = focus_proxy(v,ids)
            with archived(archive/'offline-refinement'/f'{DEV}_pointing_trace.csv').open() as stream:
                pointing = {r['visit']:[float(r['dx']),float(r['dy'])] for r in csv.DictReader(stream)}
            xy_trace = np.array([pointing[k] for k in v['visit']])
            stats = [dict(source=j,dx=corr(v['flux'][:,j],xy_trace[:,0]),dy=corr(v['flux'][:,j],xy_trace[:,1]),
                          core_fraction_plane=corr(v['flux'][:,j],width[:,i])) for i,j in enumerate(ids)]
            record('development_epoch_and_detector_checks','succeeded',spatial=spatial,focus=focus,correlations=stats,trends=trends)
    amplitudes = []
    clock = dataset_clock(Path('/metadata'))
    for row in repeats:
        visits,curve = independent_curves(archive,[row])
        q = np.quantile(curve[:,0],[.1,.9])
        time = np.array([clock[visit]['epoch'] for visit in visits])
        segments = np.split(time,np.flatnonzero(np.diff(time)>300)+1)
        amplitudes.append(dict(patch=row['patch'],source=row['source'],p10_p90_fraction=float(q[1]-q[0]),
                               elapsed_hours=float(np.ptp(time)/3600),
                               longest_five_minute_segment_hours=float(max(np.ptp(s) for s in segments)/3600)))
    counts = {p:dict(leads=sum(r['patch']==p for r in confirmed),repeats=sum(r['patch']==p for r in repeats))
              for p in (DEV,'wfi09-holdout','wfi09-fresh')}
    a,b = counts[DEV],counts['wfi09-holdout']
    p = fisher_exact([[a['repeats'],a['leads']-a['repeats']],[b['repeats'],b['leads']-b['repeats']]]).pvalue
    fields = ['patch','source','x_px','y_px','persistence_bit','flagged_discovery_visits']
    csv_output(analysis/'repeat_detector_positions.csv',[{k:r[k] for k in fields} for r in positions],fields=fields)
    csv_output(analysis/'repeat_flux_ranges.csv',amplitudes)
    detector_map(analysis/'repeat_detector_map.svg',development_xy,positions,development_controls)
    return dict(patch_counts=counts,development_holdout_fisher_p=float(p),positions=positions,spatial=spatial,
                discovery_correlations=dpairs,independent_correlations=ipairs,discovery_extrema=dpeaks,
                independent_extrema=ipeaks,pointing_and_psf=stats,psf_proxy=focus,matched_trends=trends,
                amplitude_ranges=amplitudes)
