"""Draw publication figures and standalone Roman cards from sealed pixel checkpoints."""
import json
from pathlib import Path
from tempfile import mkdtemp

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import AsinhNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle
from matplotlib.ticker import MaxNLocator, NullLocator
from astropy.visualization import make_lupton_rgb
import numpy as np

from expanded_sample import write_json
from roman_lmc_graphics_inputs import BANDS, SOURCES, WORK, Checks
from roman_lmc_two_lead_periods import sincos

INK = '#17283c'
MUTED = '#506078'
GRID = '#dfe6ed'
PAPER = '#ffffff'
MASK = '#898d92'
ACCENTS = {184508:'#005d9a',212287:'#a14519',1272:'#713c83',820:'#116a45'}
LABELS = {184508:'WFI09-184508',212287:'WFI09-212287',1272:'LMC-1272',820:'WFI01-820'}
FILENAMES = {184508:'card_WFI09_184508',212287:'card_WFI09_212287',1272:'card_LMC_1272'}
WAVELENGTH = np.array([.62,.87,1.06,1.29,1.46,1.58,1.84,2.13])

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':INK,'axes.labelcolor':INK,
                     'axes.edgecolor':'#9daabd','xtick.color':MUTED,'ytick.color':MUTED,
                     'xtick.labelsize':8,'ytick.labelsize':8,'axes.titlesize':10,
                     'axes.titleweight':'semibold','axes.titlepad':7,'pdf.fonttype':42,'ps.fonttype':42,
                     'figure.facecolor':PAPER,'savefig.facecolor':PAPER,'figure.dpi':110})


def mark(ax,name):
    ax.set_gid(f'panel:{name}')
    return ax


def image_ax(ax,*,labels=False):
    ax.set_facecolor(MASK)
    if not labels:
        ax.set_xticks([])
        ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_color('#a5afbb')


def stretch(ax,array,*,levels=None):
    valid = np.isfinite(array)
    if not valid.any() or np.ptp(array[valid])<=0:
        raise ValueError(f'Blank science image for {ax.get_gid()}')
    lo,hi = np.nanpercentile(array,[20,99.6]) if levels is None else levels
    if hi<=lo:
        raise ValueError(f'Degenerate image stretch for {ax.get_gid()}')
    cmap = plt.get_cmap('gray').with_extremes(bad=MASK)
    return ax.imshow(np.ma.masked_invalid(array),origin='lower',cmap=cmap,interpolation='none',
                     norm=AsinhNorm(linear_width=.045*(hi-lo),vmin=lo,vmax=hi))


def cross(ax,xy,color,*,size=2.8):
    x,y = xy
    gap = .78 if size<10 else size*.25
    for xx,yy in (((x-size,x-gap),(y,y)),((x+gap,x+size),(y,y)),
                  ((x,x),(y-size,y-gap)),((x,x),(y+gap,y+size))):
        ax.plot(xx,yy,color=color,lw=1,solid_capstyle='round',clip_on=True)


def arrows(ax,anchor,directions,length,*,color='white',font=8):
    for label in ('N','E'):
        unit = np.asarray(directions[label])
        end = np.asarray(anchor)+length*unit
        ax.annotate('',end,anchor,arrowprops=dict(arrowstyle='-|>',color=color,lw=1.05,
                                                   mutation_scale=8,shrinkA=0,shrinkB=0))
        point = end+length*.22*unit
        ax.text(*point,label,color=color,fontsize=font,ha='center',va='center',weight='bold',clip_on=True)


def image_scale(ax,xy,length,label):
    x,y = xy
    ax.plot([x,x+length],[y,y],color='white',lw=1.3)
    ax.text(x+length/2,y+1.0,label,color='white',fontsize=8,ha='center',va='bottom')


def title(fig,heading,subtitle):
    fig.text(.064,.962,heading,fontsize=23,weight='bold',va='top')
    fig.text(.066,.913,subtitle,fontsize=9.5,color=MUTED,va='top')


def add_overview_sources(meta, measurements_path):
    record = json.loads(measurements_path.read_text())
    sky = np.asarray(record['coordinates_icrs_deg'], dtype=float)
    if record['source'] != LABELS[820] or record['finder']['detector'] != 'WFI01' or sky.shape != (2,) or not np.isfinite(sky).all():
        raise ValueError('Invalid WFI01-820 astrometry in the discovery record')
    meta['overview_source_820'] = dict(sky=sky.tolist(), detector='WFI01', product=record['finder']['product'])


def sky_map(ax,meta):
    colors = {'WFI09':'#11738c','WFI08':'#936aa0','WFI01':'#53754e'}
    for entry in meta['dataset_q'].values():
        border = np.asarray(entry['sky'])
        ax.plot(*border.T,color='#8391a8',lw=.65,alpha=.38,ls='--',zorder=1)
    polygons = []
    for detector,entry in meta['dataset_m'].items():
        polygon = np.asarray(entry['sky'])
        polygons.append(polygon)
        ax.plot(*polygon.T,color=colors[detector],lw=1.5,zorder=2)
        ax.fill(*polygon.T,color=colors[detector],alpha=.032,zorder=0)
    offsets = {184508:(26,-14),212287:(23,-22),1272:(12,15),820:(20,22),198770:(23,17),216152:(-48,5),
               221094:(17,12),223189:(-49,-13)}
    for key,data in meta['rr_lyrae'].items():
        source = int(key)
        ax.scatter(*data['sky'],marker='D',s=15,facecolors=PAPER,edgecolors=INK,zorder=4)
        ax.annotate(str(key),data['sky'],xytext=offsets[source],textcoords='offset points',fontsize=7.5,
                    arrowprops=dict(arrowstyle='-',lw=.55,color=MUTED),zorder=5)
    sky_sources = {source:meta['sources'][str(source)]['sky'] for source in SOURCES}
    sky_sources[820] = meta['overview_source_820']['sky']
    for source,sky in sky_sources.items():
        ax.scatter(*sky,s=30,facecolors=ACCENTS[source],edgecolors=PAPER,lw=.65,zorder=6)
        ax.annotate(LABELS[source],sky,xytext=offsets[source],textcoords='offset points',fontsize=8,
                    color=ACCENTS[source],weight='bold',arrowprops=dict(arrowstyle='-',lw=.7,color=ACCENTS[source]),zorder=7)
    outlines = np.vstack([*polygons,*(np.asarray(r['sky']) for r in meta['dataset_q'].values())])
    low,high = outlines.min(axis=0),outlines.max(axis=0)
    pad = .055*(high-low)
    low,high = low-pad,high+pad
    ax.set_xlim(high[0],low[0])
    ax.set_ylim(low[1],high[1])
    cosdec = np.cos(np.deg2rad((low[1]+high[1])/2))
    ax.set_aspect(1/cosdec)
    dec = low[1]+.045*(high[1]-low[1])
    ra = high[0]-.065*(high[0]-low[0])
    size = 1/(60*np.cos(np.deg2rad(dec)))
    ax.plot([ra,ra-size],[dec,dec],color=INK,lw=1.6)
    ax.text(ra-size/2,dec+.014*(high[1]-low[1]),"1′",ha='center',va='bottom',fontsize=8)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.yaxis.set_major_locator(MaxNLocator(6))
    ax.grid(lw=.65,color=GRID)
    ax.set(xlabel='ICRS right ascension (deg)',ylabel='ICRS declination (deg)')
    handles = [Line2D([0],[0],color=c,lw=1.4,label=k) for k,c in colors.items()]
    handles.extend([Line2D([0],[0],color=MUTED,ls='--',lw=.8,label='Dataset Q'),
                    Line2D([0],[0],color=INK,marker='D',mfc=PAPER,ls='',label='OGLE RR Lyrae')])
    ax.legend(handles=handles,loc='lower right',framealpha=.94,fontsize=7.5,ncol=2)


def detector_map(ax,meta,full):
    image_ax(ax,labels=True)
    stretch(ax,full,levels=meta['stretch_levels'])
    ax.add_patch(Rectangle((700,700),2700,2700,fill=False,ls=(0,(5,4)),lw=1.05,ec='#f7dd9a'))
    ax.text(3345,760,'Central region 700–3400 px',color='#ffe8a7',fontsize=8,ha='right',va='bottom',
            bbox=dict(facecolor=INK,edgecolor='none',pad=3,alpha=.86))
    offsets = {184508:(25,-22),212287:(33,18),1272:(-25,28)}
    for source in SOURCES:
        row = meta['sources'][str(source)]
        if not row['in_discovery_frame']:
            continue
        x,y = row['discovery_pixel_xy']
        box = row.get('discovery_patch_xywh',[x-52,y-52,104,104])
        ax.add_patch(Rectangle(box[:2],*box[2:],fill=False,ec='white',lw=1.1))
        side = offsets[source][0]
        ax.annotate(LABELS[source],(x,y),xytext=offsets[source],textcoords='offset points',
                    ha='right' if side<0 else 'left',color=PAPER,fontsize=8,weight='bold',
                    bbox=dict(boxstyle='round,pad=.22',fc=ACCENTS[source],ec='white',lw=.55),
                    arrowprops=dict(arrowstyle='-',color='white',lw=.8,shrinkB=6))
    arrows(ax,(520,400),meta['wfi09_compass'],230)
    ax.set(xlabel='Detector X (px)',ylabel='Detector Y (px)',xlim=(-.5,4087.5),ylim=(-.5,4087.5))
    ax.set_xticks([0,1000,2000,3000,4000])
    ax.set_yticks([0,1000,2000,3000,4000])


def figure_one(meta,full):
    fig = plt.figure(figsize=(14.2,7.9))
    title(fig,'Roman LMC commissioning fields','Dataset M F146 detector footprints, Dataset Q pointings, and discovery-source locations')
    grid = fig.add_gridspec(1,2,left=.07,right=.978,bottom=.112,top=.855,wspace=.24,width_ratios=[1.07,1])
    a = mark(fig.add_subplot(grid[0]),'LMC sky footprints')
    b = mark(fig.add_subplot(grid[1]),'Full WFI09 discovery exposure')
    a.set_title('A   LMC sky footprints',loc='left')
    b.set_title('B   WFI09 · F146 · visit 0101802001001001001',loc='left')
    sky_map(a,meta)
    detector_map(b,meta,full)
    fig.text(.067,.025,'Panel A locates four sources. Panel B shows the WFI09 exposure. Gray pixels are masked.',fontsize=8,color=MUTED)
    return fig


def scene_labels(ax,row,*,finder):
    primary = '#5ef3ed' if finder else '#182124'
    neighbor = '#ffdd85' if finder else '#3b274c'
    target = row['finder_target_xy']
    cross(ax,target,primary,size=3.7)
    for component in row['components']:
        x,y = component['finder_xy']
        cross(ax,(x,y),neighbor,size=2.)
        label = '1252' if component['label']=='1252' else f"{component['separation_arcsec']:.2f}″"
        if label=='1252':
            ax.annotate(label,(x,y),xytext=(x+3.9,y-3.9),color=neighbor,fontsize=7,va='top',
                        arrowprops=dict(arrowstyle='-',color=neighbor,lw=.65,shrinkB=1.7),
                        bbox=dict(fc='#111929' if finder else '#ffffff',ec='none',pad=.65,alpha=.77))
            continue
        top = y < 32
        align = 'left' if x<37 else 'right'
        ax.text(x+(1.7 if align=='left' else -1.7),y+(2.1 if top else -2.1),label,
                color=neighbor,fontsize=7,ha=align,va='bottom' if top else 'top',clip_on=True,
                bbox=dict(fc='#111929' if finder else '#ffffff',ec='none',pad=.65,alpha=.77))


def finder(ax,data,row):
    mark(ax,'F146 finder')
    image_ax(ax)
    stretch(ax,data)
    scene_labels(ax,row,finder=True)
    for radius,style in ((1.75,'-'),(3.,'--')):
        ax.add_patch(Circle(row['finder_target_xy'],radius,fill=False,lw=.8,ls=style,ec='#65fff4'))
    arrows(ax,(9,40),row['finder_compass'],5.7,font=7)
    image_scale(ax,(3.0,3.),row['finder_compass']['E_px_per_arcsec'],'1″')
    ax.set(xlim=(-.5,data.shape[1]-.5),ylim=(-.5,data.shape[0]-.5))


def difference(ax,data,row):
    mark(ax,'High minus low SNR')
    image_ax(ax)
    valid = np.isfinite(data)
    if not valid.any() or np.ptp(data[valid])<=0:
        raise ValueError('Blank difference stamp')
    limit = max(3.,min(8.,float(np.nanpercentile(abs(data),99.5))))
    palette = plt.get_cmap('RdBu_r').with_extremes(bad=MASK)
    ax.imshow(np.ma.masked_invalid(data),origin='lower',cmap=palette,vmin=-limit,vmax=limit,interpolation='none')
    scene_labels(ax,row,finder=False)
    bar = ax.inset_axes([.13,.048,.74,.047])
    bar.imshow(np.linspace(-limit,limit,128)[None,:],cmap=palette,aspect='auto',extent=[-limit,limit,0,1])
    bar.set_xticks([])
    bar.set_yticks([])
    for x,label,ha in ((.12,f'−{limit:.1f}','left'),(.50,'0 σ','center'),(.88,f'+{limit:.1f}','right')):
        ax.text(x,.114,label,transform=ax.transAxes,fontsize=7,ha=ha,va='bottom',color=INK,
                bbox=dict(fc='white',ec='none',pad=.6,alpha=.82))


def color_view(fig,part,arrays,row,source,*,heading=None):
    grid = part.subgridspec(3,4,height_ratios=[4.45,1.28,1.28],hspace=.43,wspace=.12)
    channels = np.asarray([arrays[f'{source}_{band}'] for band in ('F213','F129','F087')])
    clean = np.all(np.isfinite(channels),axis=0)
    if not clean.any():
        raise ValueError(f'No common valid RGB pixels for {source}')
    strength = max(float(np.nanpercentile(np.abs(channels),97.5)),1e-8)
    # Astropy's intensity mapping briefly divides zero intensity by itself,
    # then explicitly maps those pixels to black. The DQ mask remains gray.
    with np.errstate(invalid='ignore',divide='ignore'):
        rgb = make_lupton_rgb(*np.where(clean,channels,0.),stretch=.75*strength,Q=6.)
    rgb[~clean] = [137,141,146]
    ax = mark(fig.add_subplot(grid[0,:]),'Dataset Q north-up RGB')
    image_ax(ax)
    ax.imshow(rgb,origin='lower',interpolation='none')
    cross(ax,(16,16),'white',size=3.2)
    arrows(ax,(6,25),{'N':[0,1],'E':[-1,0]},3.4,font=7)
    if heading:
        ax.set_title(heading,loc='left')
    for i,band in enumerate(BANDS):
        band_ax = mark(fig.add_subplot(grid[1+i//4,i%4]),f'Dataset Q {band}')
        image_ax(band_ax)
        data = arrays[f'{source}_{band}']
        stretch(band_ax,data)
        cross(band_ax,(16,16),'#80ffee',size=3.7)
        quantity = row['bands'][band]
        status = '≥3σ' if quantity['status']=='measured' else 'UL' if quantity['status']=='nondetection' else 'DQ' if quantity['flagged_core_pixels'] else 'QC'
        band_ax.set_title(band,fontsize=7,pad=2)
        band_ax.text(.5,.02,status,ha='center',va='bottom',transform=band_ax.transAxes,fontsize=6.2,color=PAPER,
                     bbox=dict(fc='#1b293d',ec='none',pad=.8,alpha=.9))


def plot_grid(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',lw=.6,color=GRID)
    ax.set_axisbelow(True)


def folds(fig,part,arrays,row,source):
    periods = row['periods_hours']
    grid = part.subgridspec(len(periods),1,hspace=.38)
    color = ACCENTS[source]
    for k,(period,coeff) in enumerate(zip(periods,row['coefficients'],strict=True)):
        ax = mark(fig.add_subplot(grid[k,0]),f'Phase fold {period:.3f} h')
        phase,flux,error = arrays[f'{source}_fold_{k}']
        ax.scatter(phase,flux,s=5,alpha=.24,c=color,linewidths=0,rasterized=False)
        for j in range(12):
            take = (phase>=j/12)&(phase<(j+1)/12)
            if not take.any():
                continue
            weight = error[take]**-2
            value = np.average(flux[take],weights=weight)
            center = np.average(phase[take],weights=weight)
            ax.errorbar(center,value,yerr=1/np.sqrt(weight.sum()),fmt='o',color=color,ms=3,lw=.8,capsize=1.6,zorder=4)
        curve = np.linspace(0,1,300)
        ax.plot(curve,100*(sincos(curve,1.)@np.asarray(coeff)),c=INK,lw=1.25)
        amplitude = 100*np.linalg.norm(coeff)
        ax.set_title(f'{period:.3f} h  ·  {amplitude:.2f}% semi-amplitude',loc='left',fontsize=8.2,pad=4)
        ax.set_xlim(0,1)
        ax.set_xticks([0,.25,.5,.75,1])
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.set_ylabel('Δ flux (%)',fontsize=8)
        if k==len(periods)-1:
            ax.set_xlabel('Phase',fontsize=8)
        else:
            ax.set_xticklabels([])
        plot_grid(ax)


def release_curve(fig,part,data):
    time,flux,error,block = data
    grid = part.subgridspec(1,2,wspace=.13)
    first = None
    for j,(cohort,color) in enumerate(zip(np.unique(block),('#654274','#286b78'),strict=True)):
        ax = mark(fig.add_subplot(grid[0,j],sharey=first),f'1272 F146 block {int(cohort)}')
        if first is None:
            first = ax
        take = block==cohort
        elapsed = 24*(time[take]-time[take].min())
        ax.errorbar(elapsed,flux[take],yerr=error[take],fmt='o',ms=2.5,lw=.7,capsize=1.3,color=color)
        ax.axhline(0,color=GRID,lw=.8)
        ax.set_title(f'F146 · block {int(cohort)}',loc='left',fontsize=8.4,pad=4)
        ax.set_xlabel('Hours from start',fontsize=7.8)
        ax.xaxis.set_major_locator(MaxNLocator(3,integer=True))
        ax.yaxis.set_major_locator(MaxNLocator(4))
        if j==0:
            ax.set_ylabel('Δ flux (%)',fontsize=8)
        else:
            ax.tick_params(axis='y',labelleft=False,length=0)
        plot_grid(ax)


def sed(ax,row,source,*,ab_axis=True):
    mark(ax,'Dataset Q spectral energy distribution')
    color = ACCENTS[source]
    values = []
    for band,wave in zip(BANDS,WAVELENGTH,strict=True):
        point = row['bands'][band]
        if point['status']=='measured':
            flux,error = point['flux_microjy'],point['error_microjy']
            ax.errorbar(wave,flux,yerr=error,fmt='o',color=color,ms=3.6,capsize=2,lw=.9,zorder=3)
            values.append((max(flux-error,flux*.20),flux+error))
        elif point.get('upper_3sigma_microjy'):
            limit = point['upper_3sigma_microjy']
            ax.errorbar(wave,limit,yerr=limit*.27,fmt='none',uplims=True,color=MUTED,
                        capsize=2,lw=.8,alpha=.84)
            values.append((.70*limit,limit))
    low,high = np.asarray(values).min(),np.asarray(values).max()
    ax.set(yscale='log',xlim=(.53,2.24),ylim=(low*.74,high*1.35))
    display_fluxes = np.array([1.,2.,3.,5.,10.,20.,30.,50.,100.,150.])
    shown = display_fluxes[(display_fluxes>=low*.74)&(display_fluxes<=high*1.35)]
    if len(shown)>5:
        shown = shown[::2]
    ax.set_yticks(shown,labels=[f'{value:g}' for value in shown])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xticks([.62,1.06,1.46,1.84,2.13])
    ax.set_xlabel('Pivot wavelength (µm)',fontsize=8)
    ax.set_ylabel('Flux density (µJy)',fontsize=8)
    ax.set_title('Dataset Q SED',loc='left',fontsize=8.6,pad=4)
    if ab_axis:
        def magnitude(flux):
            return 23.9-2.5*np.log10(np.maximum(flux,1e-100))

        def flux(mag):
            return 10**np.clip((23.9-mag)/2.5,-100,100)

        other = ax.secondary_yaxis('right',functions=(magnitude,flux))
        other.set_ylabel('AB mag',fontsize=7.5,labelpad=3)
        mag_min,mag_max = sorted(magnitude(np.asarray(ax.get_ylim())))
        step = .5 if mag_max-mag_min < 2.5 else 1.
        ticks = np.arange(np.ceil(mag_min/step)*step,mag_max,step)
        other.set_yticks(ticks,labels=[f'{m:.1f}' for m in ticks])
        other.yaxis.set_minor_locator(NullLocator())
        other.tick_params(labelsize=7)
    plot_grid(ax)


def figure_two(meta,arrays):
    fig = plt.figure(figsize=(13.05,14.3))
    title(fig,'Three Roman LMC variable-star candidates',
          'F146 finder images and difference maps, Dataset Q colors, and native-scene photometry')
    grid = fig.add_gridspec(3,4,left=.065,right=.934,bottom=.083,top=.854,hspace=.50,wspace=.30,
                           width_ratios=[1.,1.15,1.,1.30])
    for col,heading in enumerate(('F146 finder','Dataset Q color','High − low','Light curve and SED')):
        box = grid[0,col].get_position(fig)
        fig.text((box.x0+box.x1)/2,.883,heading,ha='center',color=MUTED,fontsize=10,weight='bold')
    for i,source in enumerate(SOURCES):
        row = meta['sources'][str(source)]
        a = fig.add_subplot(grid[i,0])
        a.set_title(LABELS[source],loc='left',color=ACCENTS[source],fontsize=12)
        finder(a,arrays[f'{source}_finder'],row)
        color_view(fig,grid[i,1],arrays,row,source)
        b = fig.add_subplot(grid[i,2])
        difference(b,arrays[f'{source}_difference'],row)
        if source==1272:
            layout = grid[i,3].subgridspec(2,1,hspace=.69)
            release_curve(fig,layout[0],arrays['1272_light_curve'])
            sed(fig.add_subplot(layout[1]),row,source)
        else:
            folds(fig,grid[i,3],arrays,row,source)
    fig.text(.065,.035,'Dataset Q composite assigns F213 / F129 / F087 to red / green / blue. Gray = masked.  UL = upper limit.  DQ = bad core pixels.',
             fontsize=8.2,color=MUTED)
    fig.text(.065,.021,'Finder rings have radii 1.75 and 3.0 detector pixels. Difference colors show formal per-pixel signal-to-noise.',fontsize=8.2,color=MUTED)
    return fig


def location_inset(ax,full,meta,source,row):
    mark(ax,'Location on WFI09')
    image_ax(ax)
    if not row['in_discovery_frame']:
        raise ValueError(f'{source} is outside the full-frame discovery image needed for its card')
    stretch(ax,full,levels=meta['stretch_levels'])
    x,y = row['discovery_pixel_xy']
    ax.add_patch(Rectangle((x-37,y-37),74,74,fc='none',ec='white',lw=1.2))
    cross(ax,(x,y),'#7dfff3',size=18.)
    radius = 245.
    ax.set(xlim=(max(-.5,x-radius),min(4087.5,x+radius)),
           ylim=(max(-.5,y-radius),min(4087.5,y+radius)))
    ax.set_title('WFI09 location',loc='left')
    arrows(ax,(max(58.,x-165),max(58.,y-151)),row['finder_compass'],39.,font=7)


def card(meta,arrays,full,source):
    row = meta['sources'][str(source)]
    fig = plt.figure(figsize=(12.4,11.4))
    phrase = {184508:'Short-period candidate with two signals at 2.641 and 2.310 hours',
              212287:'Blue periodic candidate with a 10.067-hour signal',
              1272:'Localized F146 variability with no secure period'}[source]
    title(fig,LABELS[source],f'{phrase}  ·  Roman LMC commissioning data')
    grid = fig.add_gridspec(3,3,left=.067,right=.92,bottom=.085,top=.853,hspace=.47,wspace=.35,
                           height_ratios=[1.,1.12,.30])
    location_inset(fig.add_subplot(grid[0,0]),full,meta,source,row)
    a = fig.add_subplot(grid[0,1])
    finder(a,arrays[f'{source}_finder'],row)
    a.set_title('F146 deep finder',loc='left')
    b = fig.add_subplot(grid[0,2])
    difference(b,arrays[f'{source}_difference'],row)
    b.set_title('High − low · formal SNR',loc='left')
    color_view(fig,grid[1,0],arrays,row,source,heading='Dataset Q color')
    if source==1272:
        release_curve(fig,grid[1,1],arrays['1272_light_curve'])
    else:
        folds(fig,grid[1,1],arrays,row,source)
    sed(fig.add_subplot(grid[1,2]),row,source)
    table = fig.add_subplot(grid[2,:])
    table.set_axis_off()
    table.plot([0,1],[1,1],c=GRID,transform=table.transAxes,lw=1,clip_on=False)
    ra,dec = row['sky']
    xy = row['discovery_pixel_xy']
    measured = sum(band['status']=='measured' for band in row['bands'].values())
    values = [('ICRS position',f'RA {ra:.8f}°   Dec {dec:+.8f}°'),
              ('Discovery detector',f'X {xy[0]:.3f} px   Y {xy[1]:.3f} px'),
              ('Verified measurements',f'{row["finder_visit_count"]} F146 visits   ·   {measured}/8 Q detections')]
    for i,(label,value) in enumerate(values):
        table.text(.015+i*.336,.72,label,transform=table.transAxes,color=MUTED,fontsize=8.2,va='top')
        table.text(.015+i*.336,.40,value,transform=table.transAxes,fontsize=8.8,va='top',weight='semibold')
    fig.text(.069,.035,'RGB channels are F213 / F129 / F087. Gray = masked. UL = upper limit. DQ = bad core pixels. Q exposures are non-simultaneous.',
             color=MUTED,fontsize=8)
    return fig


def save(fig,folder,name,*,pdf):
    fig.canvas.draw()
    boxes = []
    for axis in fig.axes:
        label = axis.get_gid()
        if label and label.startswith('panel:'):
            boxes.append(dict(label=label[6:],figure_box=list(axis.get_position().bounds)))
    png = folder/f'{name}.png'
    fig.savefig(png,dpi=300,metadata={'Title':name,'Software':'Roman LMC native-pixel graphics'})
    if pdf:
        fig.savefig(folder/f'{name}.pdf',dpi=300,metadata={'Title':name,'Creator':'Roman LMC native-pixel graphics'})
    plt.close(fig)
    return boxes


def gallery(meta,folder):
    lines = ['# Roman LMC discovery graphics','',
             'Roman WFI commissioning data, 11 December 2026. All finder, difference, and color panels use calibrated pixels.',
             '', '## Location map','',
             '![ICRS footprint map marking four sources and the full WFI09 discovery exposure](fig1_lmc_sky_and_detector_locations.png)',
             '', '[Vector PDF](fig1_lmc_sky_and_detector_locations.pdf)','',
             'Panel A marks WFI01-820 and the three WFI09 sources on the ICRS footprints for representative Dataset M pointings and the Dataset Q products displayed. Panel B shows the full 4088 × 4088 calibrated F146 science plane of visit `0101802001001001001` on WFI09. Axes are zero-indexed detector pixels with centers at integer coordinates. The absolute astrometric calibration remains that of the archived WCS.',
             '', '## Finder, difference images, and photometry','',
             '![Three-source finder, Dataset Q color, difference signal-to-noise, and photometry matrix](fig2_discovery_closeups_and_deblending.png)',
             '', '[Vector PDF](fig2_discovery_closeups_and_deblending.pdf)','',
             'Finder images combine the nearest clean native pixels on a 51 × 51 reference detector grid using an inverse-variance weighted median. The gray finder borders mark areas beyond the cached native stamps for the two short-period candidates. The inner and outer rings have radii of 1.75 and 3.0 px. The 1″ bar uses the local east-axis scale. Difference maps subtract phase-model troughs from peaks within each acquisition. For 1272 they use measured flux extrema within each observing block. A mask-preserving registration propagates the contributing pixel variances. Adjacent map pixels are correlated and the displayed SNR is formal and per pixel.',
             '', 'The north-up Dataset Q panels use a common 0.11″/pixel grid, with east left. The Lupton RGB assigns F213/F129/F087 to red/green/blue. Gray pixels are masked. UL denotes a calibrated upper limit, DQ a flagged core, and QC another photometric qualification failure. Upper-limit channels show the observed pixels and may contain noise or nearby sources. The RGB rendering is a field view. The SED uses verified neighbor-subtracted flux measurements and upper limits.',
             '', '| Source | ICRS RA (deg) | ICRS Dec (deg) | Discovery X (px) | Discovery Y (px) | Finder origin X, Y (px) | Usable F146 visits |',
             '| --- | ---: | ---: | ---: | ---: | --- | ---: |']
    for source in SOURCES:
        row = meta['sources'][str(source)]
        ra,dec = row['sky']
        x,y = row['discovery_pixel_xy']
        ox,oy = row['finder_origin_xy']
        lines.append(f'| {LABELS[source]} | {ra:.10f} | {dec:.10f} | {x:.5f} | {y:.5f} | {ox}, {oy} | {row["finder_visit_count"]} |')
    lines.extend(['','The four reference stars are 198770, 216152, 221094, and 223189. Their ICRS positions and OGLE identifications are in [figure metadata](figure_metadata.json).'])
    for source in SOURCES:
        row = meta['sources'][str(source)]
        centers = '; '.join(f'{c["label"]} at {c["separation_arcsec"]:.3f}″' for c in row['components'])
        peak = row['target_max_pixel_snr']
        cx,cy = row['finder_target_xy']
        lines.extend(['',f'## {LABELS[source]}','',f'![{LABELS[source]} discovery card]({FILENAMES[source]}.png)','',
                      f'The target lies at local finder pixel ({cx:.5f}, {cy:.5f}). Marked neighbors are {centers}. The maximum formal difference-map pixel SNR within 1.5 px of the target is {peak:.2f}. The period fits and the Dataset Q quality labels retain the uncertainties of the underlying photometry.'])
        if source==1272:
            timing = ', '.join(f'block {k} at MJD {v:.8f}' for k,v in row['block_start_mjd_utc'].items())
            lines.append(f'The two light-curve panels use separate time origins, {timing}.')
    lines.extend(['',f'The worst calibrated WCS round-trip residual across {meta["wcs_checks"]:,} checks was {meta["max_wcs_roundtrip_px"]:.3g} px. The renderer refines the serialized inverse against the calibrated forward WCS. [Checksums](SHA256SUMS) · [SQLite ledger](progress.sqlite3)',
                  '', '## Reproduce', '',
                  'Stage the hash-pinned Python 3.12 ARM64 graphics wheels listed in `config/roman-graphics-requirements.txt` under `tmp/roman-lmc-graphics/wheels/`. The render and verification containers install them offline into their private filesystems. All stages reuse the pinned science image with networking disabled, 1.5 CPU cores, a 2 GiB RAM and memory-plus-swap ceiling, one numerical thread, and read-only science inputs.',
                  '', '```bash', 'run=$(date -u +%Y%m%dT%H%M%SZ)',
                  'for stage in prepare render verify; do',
                  '  bash scripts/run_roman_lmc_graphics.sh "$stage" "$run" || exit 1',
                  'done', '```', ''])
    (folder/'GALLERY.md').write_text('\n'.join(lines),encoding='utf-8')


def render(record):
    checks = Checks()
    checkpoint = json.loads((WORK/'checkpoints.json').read_text())
    for name,digest in checkpoint.items():
        checks.file(WORK/name,digest)
    meta = json.loads((WORK/'figure_inputs.json').read_text())
    add_overview_sources(meta,Path('/wfi01-820-measurements.json'))
    if meta['max_wcs_roundtrip_px']>1e-4:
        raise ValueError('A prepared WCS exceeds the round-trip requirement')
    with np.load(WORK/'full_frame.npz') as file:
        full = file['image']
    with np.load(WORK/'figure_panels.npz') as file:
        arrays = {k:file[k] for k in file.files}
    time,_,_,blocks = arrays['1272_light_curve']
    meta['sources']['1272']['block_start_mjd_utc'] = {str(int(b)):float(time[blocks==b].min()) for b in np.unique(blocks)}
    folder = Path(mkdtemp(prefix='figures-',dir=WORK))
    first = 'fig1_lmc_sky_and_detector_locations'
    second = 'fig2_discovery_closeups_and_deblending'
    meta['panels'] = {first:save(figure_one(meta,full),folder,first,pdf=True)}
    record('render_full_field','succeeded',figure=first)
    meta['panels'][second] = save(figure_two(meta,arrays),folder,second,pdf=True)
    record('render_deblending_matrix','succeeded',figure=second)
    for source in SOURCES:
        name = FILENAMES[source]
        meta['panels'][name] = save(card(meta,arrays,full,source),folder,name,pdf=False)
        record('render_target_card','succeeded',source=source)
    write_json(folder/'figure_metadata.json',meta)
    gallery(meta,folder)
    write_json(WORK/'rendered_manifest.json',dict(folder=folder.name))
