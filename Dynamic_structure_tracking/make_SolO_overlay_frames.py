"""Solar Orbiter overlay frames: Metis running difference with EUI inside the occulter, a magnified EUI panel and GOES/STIX/user light curves, plus a movie.

Each frame, left: Metis VL total brightness outside the Metis occulter, and the EUI Full Sun
Imager intensity image nearest in time filling the region inside it; right: that EUI image
magnified (+-zoom_rsun, or a zoom_box that can follow solar rotation) to show the source
region. Each panel is chosen separately (metis_mode, eui_mode) as running difference, base
difference (base_time) or intensity.
Lower panel (lc_panel=1, lc_panel.draw_lc): GOES XRS-B (goes_cache.resolve_goes_pickle) on the
left axis; STIX quick-look bands (stix_bands) and/or a user CSV (user_datacsv) on right axes; for the whole window, all in Earth
light-arrival UT; a dotted line marks each frame, its Metis time shifted from Solar
Orbiter to Earth by (Earth-Sun - SolO-Sun distance)/c. Both are
reprojected onto one north-up helioprojective grid seen from Solar Orbiter at the
Metis time, so the coronagraph structures can be traced back to their source region.
Metis L2 FITS are read from metis_dir (get_Metis_imgs saves them); missing EUI L2
files are downloaded from ESA SOAR with datamine_calib_helper._soar_query/_soar_fetch.
The movie is written with track_coronagraph_flows.write_mp4 (ffmpeg with libx264).
Run: python make_SolO_overlay_frames.py (edit only the INPUT block).
Importing this file defines the INPUT values and functions only; nothing runs.
Images are aligned by helioprojective angle (same spacecraft), like
motion_inputs._build_cache: a 3-D reprojection between exposure times would
blank every off-disk pixel.
Axes are Solar X/Y in solar radii (north-up grids centred on the Sun).
Importable: metis_files, load_metis, get_eui, frame_grid, to_grid, extent_rsun, hgs_grid,
light_curves, make_frames.
"""
import os,glob,warnings
from lc_panel import get_stix,read_user_csv,draw_lc,LAT_LABEL,LAT_YLABEL,LAT_YUNIT
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import astropy.units as u
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord
from astropy.visualization import ImageNormalize,AsinhStretch
from matplotlib.colors import LogNorm
import sunpy.map
from sunpy.map.header_helper import make_fitswcs_header
from sunpy.visualization import colormaps as _sunpy_cmaps  # registers 'solar orbiterfsi174'
from scipy.ndimage import map_coordinates
from sunpy.coordinates import propagate_with_solar_surface
import datamine_calib_helper as dh
import matplotlib.dates as mdates
import pandas as pd
import pickle
from astropy.constants import c as c_light
from sunpy.coordinates import get_earth
from track_coronagraph_flows import write_mp4

#################### INPUT PARAMETER GUIDE ####################
# basedir    : event folder; every relative path below is inside it.
# outdir     : frame folder stem; frames and movie go to <outdir>_<metis_mode>-<eui_mode>/.
# metis_dir  : Metis L2 FITS folder (e.g. from Multiwb_datamine.get_Metis_imgs).
# eui_dir    : EUI FITS folder; nearest missing files are downloaded here.
# sT,eT      : UTC window of Metis images; with an 'rdiff' panel the first image is only the reference.
# eui_product: SOAR descriptor, 'eui-fsi174-image' or 'eui-fsi304-image'.
# eui_maxdt  : largest allowed Metis-EUI time difference [s]; else no EUI in the frame.
# npix       : output grid size (square); half-width is the Metis outer field edge.
# diff_clip  : percentile of |difference| over all frames that sets the grey limits.
# zoom_rsun  : half-width of the magnified EUI panel, solar radii.
# zoom_box   : None, or [x0,x1,y0,y1] Solar X/Y box in solar radii for panel (b) instead of
#              +-zoom_rsun (e.g. a tall box around chosen active regions).
# zoom_track : 1 = the zoom_box is set at the first frame and its centre then follows solar
#              differential rotation (box size fixed); 0 = box fixed in Solar X/Y.
# metis_mode : panel (a) Metis tB: 'rdiff' (running difference), 'bdiff' (base difference) or
#              'intensity' (log scale).
# eui_mode   : panel (b) EUI: 'rdiff', 'bdiff' or 'intensity'. Differences use the EUI images
#              matched to the same Metis pair (rdiff) or base image (bdiff).
# base_time  : UTC of the base image for 'bdiff' (nearest Metis image; EUI matched to it);
#              None = first Metis image in sT-eT.
# lc_panel   : 1 adds the light-curve panel: GOES on the left axis, STIX and/or the user CSV on
#              right axes (offset when both); 0 omits it.
# stix_dir   : STIX quick-look folder (Multiwb_datamine.get_STIX_LC; CSV for sT-eT reused).
# stix_bands : STIX bands to draw, from '4-10 keV', '10-15 keV', '15-25 keV', '25-50 keV',
#              '50-84 keV' (4-10 keV is the band of GOES XRS-B 1-8 A). 1-min means. None: no STIX.
# goes_folder: GOES pickle cache (plot_goes_derivative); downloaded if no file covers sT-eT.
# user_datacsv: optional light-curve CSV inside basedir (Fermi-LAT, radio, ...): datetime (UTC),
#              flux; optional flux_error or flux_error_lower/_upper, is_upper_limit,
#              time_error_seconds. None: no user curve.
# user_label, user_ylabel, user_yunit: legend label, axis name and unit of the user curve.
# user_style : 'points' (error bars, upper-limit arrows) or 'line' (dense series, e.g. radio).
# auto_axis_fix: True applies the GOES/STIX axis rule to the user axis (data within 1000x:
#     divided by 10^p, p=floor(log10(sqrt(ymin*ymax))), label 'name (x10^p unit)'; wider: log10
#     of the data, label 'log(name) (unit)'). False: user_yscale 'linear' or 'log', unscaled.
#################### INPUT ##################################################
basedir='/path/to/event_folder'  # Event folder: all relative paths below live inside it
outdir='SolO/Metis_EUI_frames'
metis_dir='SolO/Metis/metis_tb'
eui_dir='SolO/EUI/fsi174'
sT='2025-05-30T07:00:00'
eT='2025-05-31T00:00:00'
eui_product='eui-fsi174-image'
eui_maxdt=900
npix=1000
diff_clip=99.
zoom_rsun=1.6
zoom_box=None
zoom_track=0
metis_mode='rdiff'
eui_mode='intensity'
base_time=None
lc_panel=1
stix_dir='SolO/STIX'
stix_bands=['4-10 keV','15-25 keV','25-50 keV']
goes_folder='GOES'
user_datacsv=None
user_label='LAT >100 MeV'
user_ylabel='LAT flux'
user_yunit='ph cm$^{-2}$ s$^{-1}$'
auto_axis_fix=True       # True: GOES/STIX axis rule; False: user_yscale as given
user_yscale='log'        # 'linear' or 'log' (auto_axis_fix=False only)
user_style='points'
#############################################################################


def load_metis(path):
	"""Metis image (primary HDU) as a Map; zero/negative pixels (occulter, outside FoV) -> NaN."""
	with fits.open(path) as h:
		d=h[0].data.astype(float);hd=h[0].header
	d[~(d>0)]=np.nan
	return sunpy.map.Map(d,hd)

def metis_files(folder,sT,eT):
	"""Metis FITS in folder with DATE-OBS inside [sT,eT], time-sorted."""
	t0,t1=Time(sT),Time(eT)
	got=[(dh._hdr_time(p),p) for p in glob.glob(os.path.join(folder,'*.fits'))]
	return [p for t,p in sorted(got,key=lambda x:x[0].mjd) if t0<=t<=t1]

def get_eui(times,folder,product,maxdt):
	"""Nearest SOAR L2 EUI file to each time (None if none within maxdt s); downloads missing ones."""
	rows=dh._soar_query('v_sc_data_item','EUI',product,'L2',min(times)-maxdt*u.s,max(times)+maxdt*u.s)
	if not rows:return [None]*len(times)
	tr=Time([r['begin_time'] for r in rows])
	out=[]
	for t in times:
		k=int(np.argmin(np.abs((tr-t).to_value(u.s))))
		out.append(dh._soar_fetch(rows[k],folder) if abs((tr[k]-t).to_value(u.s))<=maxdt else None)
	return out

def frame_grid(m,npix):
	"""North-up helioprojective header centred on the Sun, seen from m's observer at m's time,
	with half-width equal to the farthest valid Metis pixel."""
	c=sunpy.map.all_coordinates_from_map(m)
	r=np.hypot(c.Tx,c.Ty).to_value(u.arcsec)[np.isfinite(m.data)]
	half=float(r.max())*1.02
	ref=SkyCoord(0*u.arcsec,0*u.arcsec,frame=m.coordinate_frame)
	return make_fitswcs_header((npix,npix),ref,scale=[2*half/npix]*2*u.arcsec/u.pix,rotation_angle=0*u.deg)

def to_grid(m,hdr):
	"""Sample Map m on the grid of header hdr by helioprojective angle (no 3-D transform); NaN outside m."""
	g=sunpy.map.Map(np.zeros((hdr['naxis2'],hdr['naxis1'])),hdr)
	yy,xx=np.indices(g.data.shape)
	c=g.pixel_to_world(xx*u.pix,yy*u.pix)
	sx,sy=m.world_to_pixel(SkyCoord(c.Tx,c.Ty,frame=m.coordinate_frame))
	return map_coordinates(np.asarray(m.data,float),[sy.value,sx.value],order=1,mode='constant',cval=np.nan)

def extent_rsun(meta,rsun_arcsec):
	"""imshow extent (x0,x1,y0,y1) in solar radii of a north-up helioprojective grid (CRVAL in arcsec)."""
	e=lambda k:[((v-meta[f'crpix{k}'])*meta[f'cdelt{k}']+meta.get(f'crval{k}',0))/rsun_arcsec for v in (.5,meta[f'naxis{k}']+.5)]
	return e(1)+e(2)

def hgs_grid(ax,frame,rsun_arcsec,step=15):
	"""Stonyhurst grid every step degrees (visible hemisphere) in solar radii on ax."""
	for lon in np.arange(-180,180,step):
		for lo,la in ((np.full(181,lon),np.linspace(-90,90,181)),(np.linspace(-180,180,361),np.full(361,lon/2))) if abs(lon)<90 else ((np.full(181,lon),np.linspace(-90,90,181)),):
			c=SkyCoord(lo*u.deg,la*u.deg,frame='heliographic_stonyhurst',obstime=frame.obstime).transform_to(frame)
			v=c.is_visible()
			ax.plot(np.where(v,c.Tx.to_value(u.arcsec),np.nan)/rsun_arcsec,np.where(v,c.Ty.to_value(u.arcsec),np.nan)/rsun_arcsec,color='w',lw=.5,alpha=.3)

def light_curves(sT,eT,stix_dir,stix_bands,goes_folder,user_datacsv=None,user_label=LAT_LABEL,user_ylabel=LAT_YLABEL,user_style='points',user_yunit=LAT_YUNIT,auto_axis_fix=True,user_yscale='log'):
	"""(stix, goes, user) for the light-curve panel over sT-eT, Earth light-arrival UT:
	STIX 1-min means of stix_bands (lc_panel.get_stix; None if stix_bands is None or SOAR has
	no data, e.g. before 2020), GOES XRS-B DataFrame, user CSV rows (lc_panel.read_user_csv;
	None if user_datacsv is None or has no rows in sT-eT)."""
	from goes_cache import resolve_goes_pickle
	with open(resolve_goes_pickle(goes_folder,sT,eT),'rb') as f:g=pickle.load(f)
	goes=pd.DataFrame(dict(flux=np.asarray(g['Flux'],float)),index=pd.to_datetime(g['Time'],utc=True))
	return get_stix(sT,eT,stix_dir,stix_bands),goes,read_user_csv(user_datacsv,sT,eT,user_label,user_ylabel,user_style,user_yunit,auto_axis_fix,user_yscale)

LABEL={'rdiff':'running diff.','bdiff':'base diff.'}

def make_frames(mfiles,efiles,outdir,npix=1000,diff_clip=99.,zoom_rsun=1.6,eui_mode='intensity',lc=None,lc_window=None,zoom_box=None,zoom_track=False,metis_mode='rdiff',base=0):
	"""Write one PNG per Metis image (after the first if a panel is 'rdiff'); returns the PNG paths.
	mfiles: time-sorted Metis FITS; efiles: matching EUI FITS or None (same length).
	Left: Metis outside the occulter with EUI intensity inside. Right: EUI magnified to
	+-zoom_rsun solar radii, to see the source region.
	metis_mode (panel a) and eui_mode (panel b): 'rdiff' = minus the previous image, 'bdiff' =
	minus the base image mfiles[base] (EUI: efiles[base]), 'intensity' (Metis log grey, EUI asinh).
	Difference grey limits are +-the diff_clip percentile of |difference| over all frames.
	lc: (stix, goes, user) from light_curves for a lower panel over lc_window=(sT,eT); None omits it.
	zoom_box: [x0,x1,y0,y1] in solar radii for the magnified panel instead of +-zoom_rsun.
	zoom_track: move the zoom_box centre with solar differential rotation from the first frame.
	"""
	for m in (metis_mode,eui_mode):
		if m not in ('rdiff','bdiff','intensity'):raise ValueError(f"panel mode {m!r}: use 'rdiff', 'bdiff' or 'intensity'")
	Path(outdir).mkdir(parents=True,exist_ok=True)
	frames=[];ref=None;c0=None  # ref: first magnified EUI intensity, sets the EUI stretch
	i0=1 if 'rdiff' in (metis_mode,eui_mode) else 0
	M0,eb=load_metis(mfiles[base]),efiles[base]
	prev,ep=(load_metis(mfiles[0]),efiles[0]) if i0 else (None,None)
	for mf,ef in zip(mfiles[i0:],efiles[i0:]):
		cur=load_metis(mf)
		hdr=frame_grid(cur,npix)
		mr={'rdiff':prev,'bdiff':M0}.get(metis_mode)
		diff=sunpy.map.Map(to_grid(cur,hdr)-(to_grid(mr,hdr) if mr is not None else 0),hdr)
		eui=zoom=er=None
		if ef:
			e=sunpy.map.Map(ef)
			rsa=cur.rsun_obs.to_value(u.arcsec);x0,x1,y0,y1=zoom_box if zoom_box else (-zoom_rsun,zoom_rsun,-zoom_rsun,zoom_rsun)
			if zoom_box and zoom_track:  # box centre follows the solar surface from the first frame
				if c0 is None:c0=SkyCoord((x0+x1)/2*rsa*u.arcsec,(y0+y1)/2*rsa*u.arcsec,frame=cur.coordinate_frame).make_3d()
				with propagate_with_solar_surface():c=c0.transform_to(cur.coordinate_frame)
				dx,dy=c.Tx.to_value(u.arcsec)/rsa-(x0+x1)/2,c.Ty.to_value(u.arcsec)/rsa-(y0+y1)/2
				x0,x1,y0,y1=x0+dx,x1+dx,y0+dy,y1+dy
			sc=(y1-y0)*rsa/700;shape=(700,int(round(700*(x1-x0)/(y1-y0))))
			zh=make_fitswcs_header(shape,SkyCoord((x0+x1)/2*rsa*u.arcsec,(y0+y1)/2*rsa*u.arcsec,frame=cur.coordinate_frame),scale=[sc]*2*u.arcsec/u.pix,rotation_angle=0*u.deg)
			zd=to_grid(e,zh)
			if ref is None:ref=zd.copy()
			er={'rdiff':ep,'bdiff':eb}.get(eui_mode)
			if eui_mode!='intensity':zd=zd-to_grid(sunpy.map.Map(er),zh) if er else np.full_like(zd,np.nan)
			zoom=sunpy.map.Map(zd,zh)
			k=int(max(1,np.floor(hdr['cdelt1']/e.scale.axis1.to_value(u.arcsec/u.pix))))
			if k>1:e=e.superpixel([k,k]*u.pix,func=np.nanmean)
			eui=sunpy.map.Map(to_grid(e,hdr),hdr)
		frames.append((cur.date,mr.date if mr is not None else None,diff,eui,zoom,ef,er))
		prev,ep=cur,ef
	allv=np.concatenate([f[2].data[np.isfinite(f[2].data)] for f in frames])
	lim=np.nanpercentile(np.abs(allv),diff_clip)
	mn=None if metis_mode!='intensity' else LogNorm(*np.nanpercentile(allv[allv>0],[100-diff_clip,diff_clip]),clip=False)
	en=None
	if eui_mode!='intensity':
		zv=[f[4].data[np.isfinite(f[4].data)] for f in frames if f[4] is not None]
		zlim=np.nanpercentile(np.abs(np.concatenate(zv)),diff_clip) if zv else 1.
	clear=lambda name:plt.get_cmap(name).with_extremes(bad=(0,0,0,0))
	fs=dict(label=18,tick=15,title=16,legend=13,sup=18)  # paper-size fonts
	def style(a,ylabel=True):
		a.set_xlabel(r'Solar X ($R_\odot$)',fontsize=fs['label'])
		if ylabel:a.set_ylabel(r'Solar Y ($R_\odot$)',fontsize=fs['label'])
		a.tick_params(labelsize=fs['tick']);a.set_aspect('equal')
	paths=[]
	for t,tp,diff,eui,zoom,ef,er in frames:
		rs=diff.rsun_obs.to_value(u.arcsec)
		wr=[1,(zoom_box[1]-zoom_box[0])/(zoom_box[3]-zoom_box[2])] if zoom_box else [1,1]
		fig=plt.figure(figsize=(7.5*(1+wr[1]),11 if lc else 7.8))
		gs=fig.add_gridspec(2 if lc else 1,2,height_ratios=[4,1.6] if lc else [1],width_ratios=wr,hspace=.32,wspace=.3 if zoom_box else .22)
		ax=fig.add_subplot(gs[0,0]);E=extent_rsun(diff.meta,rs)
		ax.set_facecolor('black')
		if ref is not None and en is None:
			v=ref[np.isfinite(ref)&(ref>0)]
			en=ImageNormalize(vmin=np.percentile(v,2),vmax=np.percentile(v,99.9),stretch=AsinhStretch(0.01),clip=False)  # clip=True would paint masked pixels
		if eui is not None:ax.imshow(np.ma.masked_invalid(eui.data),origin='lower',extent=E,cmap=clear('solar orbiterfsi174'),norm=en)
		ax.imshow(np.ma.masked_invalid(diff.data),origin='lower',extent=E,cmap=clear('gray'),**(dict(vmin=-lim,vmax=lim) if metis_mode!='intensity' else dict(norm=mn)))
		ax.add_patch(plt.Circle((0,0),1,fill=False,color='w',lw=.6,alpha=.6));style(ax)
		ax.set_title((f'(a) Metis tB {t.isot[11:19]} UT' if metis_mode=='intensity' else f'(a) Metis tB {LABEL[metis_mode]} {t.isot[11:16]}−{tp.isot[11:16]} UT')+'\n+ EUI inside the occulter',fontsize=fs['title'])
		bx=fig.add_subplot(gs[0,1]);bx.set_facecolor('black')
		if zoom is not None:
			Z=extent_rsun(zoom.meta,rs);band=f'EUI {eui_product.split("fsi")[1][:3]} Å'
			if eui_mode!='intensity':
				bx.imshow(np.ma.masked_invalid(zoom.data),origin='lower',extent=Z,cmap=clear('gray'),vmin=-zlim,vmax=zlim)
				title=f'(b) {band} {LABEL[eui_mode]} {sunpy.map.Map(ef).date.isot[11:16]}−{sunpy.map.Map(er).date.isot[11:16] if er else "none"} UT'
			else:
				bx.imshow(np.ma.masked_invalid(zoom.data),origin='lower',extent=Z,cmap=clear('solar orbiterfsi174'),norm=en)
				title=f'(b) {band} {sunpy.map.Map(ef).date.isot[11:19]} UT'
			hgs_grid(bx,zoom.coordinate_frame,rs)
			bx.set_xlim(Z[:2]);bx.set_ylim(Z[2:])
			if zoom_box:title=title.replace(' diff. ',' diff.\n')
			bx.set_title(title,fontsize=fs['title'])
		else:bx.set_title('(b) no EUI image within eui_maxdt',fontsize=fs['title'])
		style(bx)
		o=diff.observer_coordinate
		fig.suptitle(f'Solar Orbiter {t.isot[:10]}  ·  Stonyhurst lon {o.lon.to_value(u.deg):+.0f}°, lat {o.lat.to_value(u.deg):+.0f}°, '
			f'{diff.dsun.to_value(u.AU):.2f} AU',fontsize=fs['sup'])
		if lc:  # GOES (left axis), STIX and/or user CSV (right axes) for the whole window; line at this frame
			te=(t+(get_earth(t).radius-diff.dsun)/c_light).to_datetime()  # Metis time -> Earth light-arrival
			lx=fig.add_subplot(gs[1,:]);draw_lc(lx,lc[1],lc[0],lc[2],lc_window,te,fs['label'],fs['tick'],'above',fs['legend'])
			lx.set_xlabel(f'Time (UT, Earth light-arrival) on {lc_window[0][:10]}',fontsize=fs['label'])
			lx.text(.01,.95,'(c)',transform=lx.transAxes,va='top',fontsize=fs['title'])
		p=os.path.join(outdir,f'Metis_EUI_{metis_mode}-{eui_mode}_{t.strftime("%Y%m%d_%H%M%S")}.png')
		fig.savefig(p,dpi=110,bbox_inches='tight');plt.close(fig)
		paths.append(p)
	return paths

if __name__=='__main__':
	cwd=os.getcwd()
	os.chdir(basedir)
	try:
		warnings.filterwarnings('ignore')
		mfiles=metis_files(metis_dir,sT,eT)
		print(f'{len(mfiles)} Metis images in {sT} -- {eT}')
		efiles=get_eui([dh._hdr_time(p) for p in mfiles],eui_dir,eui_product,eui_maxdt)
		print(f'{sum(e is not None for e in efiles)} frames have an EUI image within {eui_maxdt} s')
		out=f'{outdir}_{metis_mode}-{eui_mode}'
		base=0 if base_time is None else int(np.argmin([abs((dh._hdr_time(p)-Time(base_time)).to_value(u.s)) for p in mfiles]))
		lc=light_curves(sT,eT,stix_dir,stix_bands,goes_folder,user_datacsv,user_label,user_ylabel,user_style,user_yunit,auto_axis_fix,user_yscale) if lc_panel else None
		paths=make_frames(mfiles,efiles,out,npix,diff_clip,zoom_rsun,eui_mode,lc,(sT,eT),zoom_box,bool(zoom_track),metis_mode,base)
		print(f'{len(paths)} frames in {out}')
		mp4=Path(out)/(f'Metis_tB{metis_mode}_EUI'+eui_product.split('fsi')[1][:3]+eui_mode+('_zoomtrack' if zoom_box and zoom_track else '_zoombox' if zoom_box else '')+'.mp4')
		write_mp4(paths,mp4);print(f'Saved MP4 of {len(paths)} frames: {mp4}')
	finally:
		os.chdir(cwd)
