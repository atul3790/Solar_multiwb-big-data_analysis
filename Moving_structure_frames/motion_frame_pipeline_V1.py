"""V1 of motion_frame_pipeline: same detection, flow and plots, plus the COR2+HI1 image processing.

flow_input: 'intensity' (default) or 'base_difference' (TV-L1 on frame - base);
flow_bin: TV-L1 on flow_bin x flow_bin pixel blocks; 'auto' (default) sets it from
the grid pixel size and frame spacing (motion_inputs.auto_flow_bin: C2 6, C3 1),
an integer overrides it (1 = grid pixels, the earlier behaviour). See motion_inputs. A reused
cache must have been built (or recomputed) for the same flow_input and flow_bin.
Both are added to parameters.json.
use_CDAW_pngs (LASCO C2): cache from the CDAW running-difference and intensity
PNGs instead of FITS (cdaw_inputs; files in <LASCO_imgfolder>/CDAW); skips
prepare_sources.fill_coronagraph and names the cache V1_LASCO_C2_CDAW_*.
helioviewer: 0 never fetches, converts or uses Helioviewer images
(motion_inputs.select_family with use_helioviewer=False).
colorbar_style / speed_limits / speed_bins: speed colour bar, passed to
track_coronagraph_flows.render_frames ('continuous' or 'discrete', 'auto' limits/bands).

Differences from motion_frame_pipeline.make_frames (which is left unchanged):
- noise_model ('ring' default, 'global', 'none'): difference images are put in
  noise (sigma) units by single_noise_model.apply_noise_model, so detect_floor
  and bright_contrast are in sigma; 'none' keeps input image units.
- display_stretch / display_soft / display_limit / display_smooth_px: display
  only (detection unaffected), as in the COR2+HI1 frames.
- diff_panel: 'both' (default, as before), 'base' or 'running'.
- AR rectangle: ar_half_lon/ar_half_lat seeded every AR_seed_spacing_deg; AR loops
  need one footpoint inside it when trace_longARrooted_loops=1 (large AR-rooted
  loops kept), both when 0; no arcsec box.
- show_vectors: False hides velocity arrows and the speed colour bar.
- reuse_cache: 'latest' or a cache folder redraws only (no downloads, alignment
  or flow); the cache's noise model is switched to noise_model first.
V1 caches are named V1_<craft|LASCO>_<detector>_* so the original launchers'
caches are never modified.
mission='SOLO': Solar Orbiter Metis (instrument 'VLD' visible light or 'UVD'
Lyman-alpha; spacecraft='SOLO') from STEREO_imgfolder=<root>/<product>/maps, the
EUI disk from EUVI_fold=<root>/<product> with EUVI_wave 174/304. Downloads go
through get_Metis_imgs/get_SolO_imgs; no Helioviewer route. r_inner/r_outer None
use the Metis header field (INN_FOV/OUT_FOV) with a 5%/3% margin.
STIX_folder: folder for Multiwb_datamine.get_STIX_LC (CSV reused when present);
its stix_band light curve goes on a right axis of the light-curve panel (lc_panel), GOES
on the left. None (or no STIX data, e.g. before 2020): no STIX.
user_datacsv (None: none), user_label, user_ylabel, user_style ('points' or 'line'): the
user light curve (e.g. Fermi-LAT, radio) on another right axis.
"""
from lc_panel import get_stix,LAT_LABEL,LAT_YLABEL,LAT_YUNIT
from pathlib import Path
import tempfile,json
import sunpy.map
from datamine_calib_helper import load_map  # truthful WCS for every source
from astropy.time import Time
from prepare_sources import fill_coronagraph,fill_disk,prepare_pfss,ensure_hv_coronagraph,ensure_hv_disk
from motion_inputs import make_motion_cache,check_flow_input,resolve_flow_bin
from single_noise_model import apply_noise_model
from goes_cache import resolve_goes_pickle
from track_coronagraph_flows import render_frames

def make_frames_V1(mission,*, noise_model='ring', ring_step_rsun=1., ring_strength=.7, reuse_cache=None,
	diff_panel='both', display_stretch='asinh', display_soft=1., display_limit=40., display_smooth_px=1., show_vectors=True, plot_style=None, pfss_linewidth=1.5, base_region_span_rsun=None,
	sT, eT, dT, base_diff_DT,
	max_image_dt, reference_lookback, max_gap_seconds, input_folder,
	disk_max_minutes, download, helioviewer, pfss_needed,
	pfss_dir, gong_cache, PFSS_dT, rss,
	nrho, r_seed, n_lon, n_lat,
	focus_AR, NOAA_number, AR_time, SRS_file,
	AR_seed_spacing_deg=1., trace_longARrooted_loops=1, n_AR_open=None, AR_r_seed=1.01,
	AR_lookup_max_age, AR_closedB_col, AR_openB_col, closed_field_color,
	n_open, n_global_closed, n_closed, ar_half_lon,
	ar_half_lat, npix, r_inner,
	r_outer, spoke_pa, spoke_halfwidth, spoke_arrow_buffer_deg,
	mask_buffer_px, detect_sigma, detect_floor, detect_min_area,
	region_span_rsun, weak_bright_factor, flow_support_radius_rsun, bright_contrast,
	bright_min_area, arrow_min_area, edge_spacing, support_radius,
	min_support, min_displacement, user_datacsv, goes_folder,
	goes_download, goes_pickle, goes_csv, bright_border,
	dark_border, new_border, border_width, arrow_length_pixels, centroid_arrow_length_pixels,
	speed_bins, dpi, outdir, final_image_folder,
	LASCO=None, LASCO_imgfolder=None, need_LASCO_calib=None, SDO_fold=None,
	SDO_instrument=None, SDO_product=None, SDO_dT=None, spacecraft=None,
	instrument=None, STEREO_imgfolder=None, polar=None, EUVI_fold=None,
	EUVI_wave=None, EUVI_dT=None, detect_smooth_px=1.5, bright_contrast_snr=False,
	region_min_width_rsun=0., region_max_aspect=None, AR_loop_reach_deg=None, flow_input='intensity', flow_bin='auto', colorbar_style='discrete', speed_limits='auto', use_CDAW_pngs=False, STIX_folder=None, stix_band='4-10 keV',
	user_label=LAT_LABEL, user_ylabel=LAT_YLABEL, user_style='points', user_yunit=LAT_YUNIT, auto_axis_fix=True, user_yscale='log'):
	"""Prepare and render one event using settings from its launcher (V1 options in the module docstring)."""
	check_flow_input(flow_input)
	if flow_bin!='auto' and int(flow_bin)<1:raise ValueError("flow_bin must be 'auto' or a positive integer.")
	root=Path(input_folder).expanduser().resolve()
	def source(path):
		return root/Path(path).expanduser() if path is not None else None
	if Time(eT)<=Time(sT) or Time(base_diff_DT)>Time(sT) or dT<=0:
		raise ValueError('Require eT > sT, base_diff_DT <= sT, and positive dT.')
	mode=mission.upper()
	if mode not in ('LASCO','STEREO','SOLO'):raise ValueError('mission must be LASCO, STEREO or SOLO.')
	detector=(LASCO if mode=='LASCO' else instrument).upper()
	limits={'C2':(2.2,6.),'C3':(4.,30.),'COR1':(1.5,4.),'COR2':(2.5,15.),'VLD':(None,None),'UVD':(None,None)}
	if detector not in {'LASCO':('C2','C3'),'STEREO':('COR1','COR2'),'SOLO':('VLD','UVD')}[mode]:
		raise ValueError('Detector does not match mission.')
	craft=None if mode=='LASCO' else 'SOLO' if mode=='SOLO' else spacecraft.upper()
	if craft not in (None,'A','B','SOLO'):raise ValueError('spacecraft must be A or B.')
	lo=limits[detector][0] if r_inner is None else r_inner
	hi=limits[detector][1] if r_outer is None else r_outer
	if lo is not None and hi is not None and not 0<=lo<hi:raise ValueError('Require 0 <= r_inner < r_outer.')
	folder=source(LASCO_imgfolder if mode=='LASCO' else STEREO_imgfolder)
	model=source(pfss_dir)
	if pfss_needed and model is None:raise ValueError('Set pfss_dir.')
	if user_datacsv and not source(user_datacsv).is_file():raise FileNotFoundError(f'Missing light-curve input: {source(user_datacsv)}')
	goes_p,goes_c=source(goes_pickle),source(goes_csv)
	if goes_p is None and goes_c is None:
		goes_p=resolve_goes_pickle(source(goes_folder),sT,eT,goes_download)
	if not (goes_p or goes_c).is_file():raise FileNotFoundError(goes_p or goes_c)
	print(f'GOES input: {goes_p or goes_c}',flush=True)
	panels={'both':('base_difference','running_difference'),'base':('base_difference',),'running':('running_difference',)}.get(str(diff_panel).lower())
	if panels is None:raise ValueError("diff_panel must be 'both', 'base' or 'running'.")
	dest=source(outdir);dest.mkdir(parents=True,exist_ok=True)
	cache_root=dest/'motion_cache';cache_root.mkdir(exist_ok=True)
	if use_CDAW_pngs and (mode!='LASCO' or detector!='C2'):raise ValueError('use_CDAW_pngs supports LASCO C2 only.')
	prefix=f'V1_{craft or "LASCO"}_{detector}_'+('CDAW_' if use_CDAW_pngs else '')
	if reuse_cache:
		if reuse_cache=='latest':
			found=sorted((p for p in cache_root.glob(prefix+'*') if use_CDAW_pngs or '_CDAW_' not in p.name),key=lambda p:p.stat().st_mtime)
			if not found:raise FileNotFoundError(f'No {prefix}* cache in {cache_root}.')
			motion_cache=found[-1]
		else:
			motion_cache=Path(reuse_cache).expanduser()
			if not motion_cache.is_absolute():motion_cache=root/motion_cache
		if not (motion_cache/'times.json').is_file():raise FileNotFoundError(f'Not a motion cache: {motion_cache}')
		check_cache_flow_input(motion_cache,flow_input,flow_bin)
		print(f'Redraw only, reusing {motion_cache}',flush=True)
		download=False
	if download and not use_CDAW_pngs:
		fill_coronagraph(folder,detector,craft,sT,eT,dT,base_diff_DT,reference_lookback,
			max_image_dt,need_LASCO_calib,polar,helioviewer)
	if lo is None or hi is None:  # Metis: field from the header (degrees) in Rsun
		from motion_inputs import inventory
		rows=inventory(folder,detector,craft)
		if not rows:raise FileNotFoundError(f'No Metis {detector} FITS under {folder}.')
		h=rows[0][2];deg=3600./float(h['RSUN_ARC'])
		lo=float(h['INN_FOV'])*deg*1.05 if lo is None else lo
		hi=float(h['OUT_FOV'])*deg*.97 if hi is None else hi
		print(f'Metis field: r_inner={lo:.2f}, r_outer={hi:.2f} Rsun',flush=True)
	# Science FITS if they cover every cadence slot; otherwise Helioviewer maps_HV.
	# Route Level-1 -> Helioviewer -> Level-0.5 (STEREO always; LASCO when
	# need_LASCO_calib is True). need_LASCO_calib=False keeps Level-0.5 first.
	prefer_hv=bool(craft) or need_LASCO_calib is not False
	if not reuse_cache and use_CDAW_pngs:  # CDAW PNGs in <LASCO_imgfolder>/CDAW
		from cdaw_inputs import make_cdaw_cache
		motion_cache=Path(tempfile.mkdtemp(prefix=prefix,dir=cache_root))
		make_cdaw_cache(folder/'CDAW',sT,eT,dT,base_diff_DT,reference_lookback,max_image_dt,max_gap_seconds,lo,hi,motion_cache,
			detector=detector,download=download,flow_input=flow_input,flow_bin=flow_bin)
	elif not reuse_cache:
		ensure_hv_coronagraph(folder,detector,craft,sT,eT,dT,base_diff_DT,reference_lookback,
			max_image_dt,download,helioviewer,prefer_hv)
		motion_cache=Path(tempfile.mkdtemp(prefix=prefix,dir=cache_root))
		make_motion_cache(folder,detector,craft,sT,eT,dT,base_diff_DT,reference_lookback,
			max_image_dt,max_gap_seconds,npix,lo,hi,motion_cache,prefer_helioviewer=prefer_hv,flow_input=flow_input,flow_bin=flow_bin,use_helioviewer=bool(helioviewer))
	apply_noise_model(motion_cache,noise_model,ring_step_rsun,ring_strength)
	if download:
		disk_folder=source(EUVI_fold if craft else SDO_fold)
		if disk_folder is not None:
			fill_disk(disk_folder,'EUI' if craft=='SOLO' else 'EUVI' if craft else SDO_instrument,
				EUVI_wave if craft else SDO_product,load_map(motion_cache/'reference_grid.fits'),
				craft,sT,eT,EUVI_dT if craft else SDO_dT,disk_max_minutes,helioviewer)
	disk_folder=source(EUVI_fold if craft else SDO_fold)
	if disk_folder is not None and craft!='SOLO':
		ensure_hv_disk(disk_folder,'EUVI' if craft else SDO_instrument,
			EUVI_wave if craft else SDO_product,load_map(motion_cache/'reference_grid.fits'),
			craft,sT,eT,EUVI_dT if craft else SDO_dT,disk_max_minutes)
	pfss_models=None
	if pfss_needed:
		if PFSS_dT is not None:
			pfss_models=prepare_pfss(model,sT,eT,PFSS_dT,download,source(gong_cache),
				dict(rss=rss,nrho=nrho,r_seed=r_seed,n_lon=n_lon,n_lat=n_lat))
		if not pfss_models and not any((p.parent/'metadata.json').is_file() for p in model.rglob('field_lines.npz')):
			raise FileNotFoundError(f'No saved PFSS model in {model}.')
	stix=get_stix(sT,eT,source(STIX_folder),stix_band) if STIX_folder else None  # Earth light-arrival time; None before 2020
	frames=source(final_image_folder) if final_image_folder else dest/'frames'
	render_frames(motion_cache,
		panel_keys=panels,
		display_stretch=display_stretch,
		display_soft=display_soft,
		display_limit=display_limit,
		display_smooth_px=display_smooth_px,
		show_vectors=show_vectors,
		sT=sT,
		eT=eT,
		LASCO=detector,
		SDO_fold=source(SDO_fold),
		EUVI_fold=source(EUVI_fold),
		pfss_dir=model,
		outdir=dest,
		final_image_folder=frames,
		SDO_instrument=SDO_instrument,
		SDO_product=SDO_product,
		EUVI_wave=EUVI_wave,
		focus_AR=focus_AR,
		ar_seed_spacing_deg=AR_seed_spacing_deg,
		ar_long_loops=bool(trace_longARrooted_loops),
		n_AR_open=n_AR_open,
		AR_r_seed=AR_r_seed,
		NOAA_number=NOAA_number,
		AR_time=AR_time,
		SRS_file=source(SRS_file),
		AR_lookup_max_age=AR_lookup_max_age,
		AR_closedB_col=AR_closedB_col,
		AR_openB_col=AR_openB_col,
		closed_field_color=closed_field_color,
		pfss_linewidth=pfss_linewidth, plot_style=plot_style,
		user_datacsv=source(user_datacsv) if user_datacsv else None,user_label=user_label,user_ylabel=user_ylabel,user_style=user_style,user_yunit=user_yunit,auto_axis_fix=auto_axis_fix,user_yscale=user_yscale,
		goes_pickle=goes_p,
		goes_csv_input=goes_c,
		edge_spacing=edge_spacing,
		support_radius=support_radius,
		min_support=min_support,
		min_displacement=min_displacement,
		arrow_length_pixels=arrow_length_pixels,
		centroid_arrow_length_pixels=centroid_arrow_length_pixels,
		speed_bins=speed_bins,
		colorbar_style=colorbar_style,
		speed_limits=speed_limits,
		pfss_needed=pfss_needed,
		pfss_models=pfss_models,
		disk_max_minutes=disk_max_minutes,
		bright_border=bright_border,
		dark_border=dark_border,
		new_border=new_border,
		border_width=border_width,
		n_open=n_open,
		n_global_closed=n_global_closed,
		n_closed=n_closed,
		ar_half_lon=ar_half_lon,
		ar_half_lat=ar_half_lat,
		ar_half_box_arcsec=None,
		spoke_pa=spoke_pa,
		spoke_halfwidth=spoke_halfwidth,
		spoke_arrow_buffer_deg=spoke_arrow_buffer_deg if spoke_halfwidth>0 else 0.,
		mask_buffer_px=mask_buffer_px,
		detect_sigma=detect_sigma,
		detect_min_area=detect_min_area,
		region_span_rsun=region_span_rsun,
		base_region_span_rsun=base_region_span_rsun,
		weak_bright_factor=weak_bright_factor,
		flow_support_radius_rsun=flow_support_radius_rsun,
		bright_contrast=bright_contrast,
		bright_contrast_snr=bright_contrast_snr,
		detect_smooth_px=detect_smooth_px,
		region_min_width_rsun=region_min_width_rsun,
		region_max_aspect=region_max_aspect,
		ar_loop_reach_deg=AR_loop_reach_deg,
		bright_min_area=bright_min_area,
		arrow_min_area=arrow_min_area,
		detect_floor=detect_floor,
		max_gap_seconds=max_gap_seconds,
		dpi=dpi,
		stix=stix)
	record_flow_input(frames,flow_input,resolve_flow_bin(motion_cache,flow_bin))
	return motion_cache

def check_cache_flow_input(cache,flow_input,flow_bin=1):
	"""Raise ValueError if a reused cache was built for another flow_input or flow_bin (use recompute_flow on a copy)."""
	cache=Path(cache);f=cache/('combined_scales.json' if (cache/'combined_scales.json').is_file() else 'noise_scales.json')
	info=json.loads(f.read_text()) if f.is_file() else {}
	if flow_bin=='auto':
		from motion_inputs import resolve_flow_bin
		flow_bin=resolve_flow_bin(cache,'auto') if (cache/'coordinates.npz').is_file() and not (cache/'combined_scales.json').is_file() else 1
	have=(info.get('flow_input','intensity'),info.get('flow_bin',1))
	if have!=(flow_input,int(flow_bin)):raise ValueError(f"{cache} has flow_input={have[0]!r}, flow_bin={have[1]}; launcher asks {flow_input!r}, {int(flow_bin)}. "
		f"Copy the cache and run recompute_flow(copy,{flow_input!r},flow_bin={int(flow_bin)}), or change the launcher.")

def record_flow_input(frames,flow_input,flow_bin=1):
	"""Add flow_input and flow_bin to the parameters.json that render_frames wrote in frames."""
	p=Path(frames)/'parameters.json'
	if p.is_file():d=json.loads(p.read_text());d.update(flow_input=flow_input,flow_bin=int(flow_bin));p.write_text(json.dumps(d,indent=2))

