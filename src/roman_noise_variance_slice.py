"""Read delivered Roman variance components on one locally available Level 2 overlap."""
import json
from pathlib import Path

import numpy as np
from roman_datamodels import datamodels

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
import roman_dense_photometry as dense
from roman_dense_cutouts import REFERENCE_VISIT, existing_products, sha
from roman_noise_audit import MANIFEST, cohorts
from roman_precision_followup import ORIGIN, PATCH
from roman_visit_precision import aperture_geometry, mad

VISIT = '0101802001001001089'


def weights(frame,center):
    geom = aperture_geometry(frame[0].shape,center,3.)
    if geom is None:
        return None
    region,xx,yy,distance,area = geom
    image,error,_,mask,_ = frame
    annulus = (distance>=7)&(distance<=10)&~mask[region]
    if mask[region][area>0].any() or annulus.sum()<30:
        return None
    sky = image[region][annulus]
    annulus &= abs(image[region]-np.median(sky))<=4*max(mad(sky),1e-10)
    if annulus.sum()<25:
        return None
    design = np.stack((np.ones_like(xx),(xx-center[0])/10,(yy-center[1])/10),axis=-1)
    sig = error[region][annulus]
    operator = np.linalg.pinv(design[annulus]/sig[:,None])/sig
    weight = area.copy()
    weight[annulus] = -(area[...,None]*design).sum(axis=(0,1))@operator
    return region,weight


def run(output,record):
    archive = Path('/archive')
    products = existing_products(archive)
    row = products[VISIT]
    source = archive/row['path']
    if sha(source)!=row['sha256']:
        raise ValueError('Unexpected source variance product checksum')
    with datamodels.open(archive/products[REFERENCE_VISIT]['path']) as model:
        ref = model.meta.wcs
    manifest = json.loads(MANIFEST.read_text())
    row, = [r for r in manifest['visits'] if r['visit']==VISIT]
    path = Path('/dense')/row['cutout']
    if sha(path)!=row['cutout_sha256']:
        raise ValueError('Unexpected variance cutout checksum')
    frame,wcs,bounds,_ = dense.load_patch(path,PATCH)
    xy,ids,_,_,_,_ = dense.reference_catalog(archive,ref,PATCH,record,patch_origin=ORIGIN)
    _,cat,_,_,_ = dense.geometry(frame,bounds,ref,wcs,xy,ids)
    paired,_ = cohorts()
    wanted = {s for s,_ in paired}
    x,y,_,_ = bounds
    h,w = frame[0].shape
    with datamodels.open(source) as model:
        variance = {key:np.asarray(getattr(model,key)[y:y+h,x:x+w],dtype=float)
                    for key in ('var_poisson','var_rnoise','var_flat') if getattr(model,key,None) is not None}
    rows = []
    for j,star in enumerate(ids):
        if star not in wanted:
            continue
        geom = weights(frame,cat[ids[j]])
        if geom is None:
            continue
        region,weight = geom
        use = weight!=0
        err_var = float(np.sum((weight[use]*frame[1][region][use])**2))
        parts = {key:float(np.sum(weight[use]**2*value[region][use])) for key,value in variance.items()}
        rows.append(dict(star=int(star),err_variance=err_var,variance=parts,
                         fraction_of_err_variance={key:val/err_var for key,val in parts.items()}))
    result = dict(visit=VISIT,available_components=list(variance),stars=len(rows),measurements=rows,
                  combined_fraction={key:float(np.median([r['fraction_of_err_variance'][key] for r in rows]))
                                     for key in variance} if rows else {})
    write_json(output/'one_visit_variance_planes.json',result)
    record('estimate_variance_planes_at_reference_visit','succeeded',**result)


if __name__=='__main__':
    output=Path('/output')
    with progress_run(output/'progress.sqlite3','roman_one_visit_variance_planes') as record:
        with resource_log(output/'variance_planes_resources.csv',working_set_guard=True) as metrics:
            run(output,record)
        record('resource_monitor','succeeded',**metrics)
