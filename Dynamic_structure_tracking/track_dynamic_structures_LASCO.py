"""LASCO C2/C3 dynamic-structure tracking frames: contours, edge and centroid flow arrows, PFSS, disk and GOES/STIX/user light curves.

Detects bright and dark structures in quiet-base and running difference images
(in noise-sigma units with a ring noise profile), tracks their apparent motion
with TV-L1 optical flow, and draws them with projected PFSS field lines, an
optional disk image and the GOES/STIX/user light curves. Saves PNG frames, an MP4,
edge/centroid vector CSVs and a reusable motion cache (reuse_cache redraws only).
Image source: one product family per run (never mixed). need_LASCO_calib=True prefers
Level-1, False prefers Level-0.5; Helioviewer is the fallback only with helioviewer=1
(rule in the guide below). use_CDAW_pngs=1 (C2 only) builds the cache from the CDAW
running-difference and intensity PNGs instead of FITS (cdaw_inputs.py).
Uses motion_frame_pipeline_V1.make_frames_V1.
Settings: a parameter file (param_file below); defaults and guide in inputs/LASCO_flow_inputs.py.
"""
import sys
from pathlib import Path
_core=str(Path(__file__).resolve().parent/'core')
if _core not in sys.path:sys.path.insert(0,_core)  # worker modules
from load_params import load_params
from motion_frame_pipeline_V1 import make_frames_V1


#################### INPUT ##################################################
# param_file: Python file of settings (name=value lines). The default,
#     inputs/LASCO_flow_inputs.py,
#     holds every setting and the parameter guide.
#     Copy it for other setups (e.g. one per event); settings a copy
#     leaves out keep the values in inputs/. An unknown name stops the
#     run. Relative paths: current folder first, else this folder.
#     A path on the command line replaces it:
#     python track_dynamic_structures_LASCO.py my_settings.py
param_file='inputs/LASCO_flow_inputs.py'
#############################################################################

if __name__=='__main__':
	_here=Path(__file__).resolve().parent
	if len(sys.argv)>1:param_file=sys.argv[1]  # a path on the command line replaces param_file
	_pf=Path(param_file);_pf=(_pf if _pf.is_absolute() or _pf.exists() else _here/_pf).resolve()
	globals().update(load_params(_here/'inputs'/'LASCO_flow_inputs.py',_pf));print('Settings:',_pf)
	AR_time=AR_time or sT
	if legend_size is None:legend_size=xtick_size
	_unset=[k for k in ('basedir','sT','eT','base_diff_DT') if k in globals() and ('YYYY' in str(globals()[k]) or str(globals()[k]).startswith('/path/to'))]
	if _unset:raise ValueError('Set these in the parameter file first: '+', '.join(_unset))
	if save_PFSS_maps:  # AR + full-Sun PFSS maps at the sT-eT midpoint, saved in basedir
		import solar_overlay as _so;from astropy.time import Time as _T
		try:_so.pfss_context_maps((_T(sT)+(_T(eT)-_T(sT))/2).isot,'SDO',{1:'HMI',2:'AIA'}.get(SDO_instrument_choice) if SDO_fold else None,SDO_product,img_folder=SDO_fold or None,basedir=basedir,pfss_dir=pfss_dir,rss=rss,nrho=nrho,r_seed=r_seed,n_lon=n_lon,n_lat=n_lat,PFSS_dT=PFSS_dT or 6.,gong_cache=gong_cache,SRS_folder=SRS_file,closed_field_color=closed_field_color,NOAA_number=NOAA_number if focus_AR else None,ar_half_lon=ar_half_lon,ar_half_lat=ar_half_lat,AR_seed_spacing_deg=AR_seed_spacing_deg,trace_longARrooted_loops=bool(trace_longARrooted_loops),AR_r_seed=AR_r_seed,n_closed=n_closed,n_AR_open=None if n_AR_open in ('',None) or n_AR_open!=n_AR_open else int(n_AR_open),n_global_closed=n_global_closed,AR_closedB_col=AR_closedB_col,AR_openB_col=AR_openB_col,maps='both' if save_PFSS_maps is True else save_PFSS_maps,max_image_dt=float(disk_max_minutes or 60)*60,AR_loop_reach_deg=None if AR_loop_reach_deg=='' else float(AR_loop_reach_deg))
		except Exception as exc:print('PFSS maps not saved:',exc)
	plot_style=dict(
		xlabel=xlabel,
		ylabel=ylabel,
		xticks=xticks,
		yticks=yticks,
		xlabel_size=xlabel_size,
		ylabel_size=ylabel_size,
		xtick_size=xtick_size,
		ytick_size=ytick_size,
		title=title,
		title_size=title_size,
		subtitle_size=subtitle_size,
		base_title=base_title,
		running_title=running_title,
		panel_title_size=panel_title_size,
		legend=legend,
		legend_loc=legend_loc,
		legend_size=legend_size,
		colorbar_label=colorbar_label,
		colorbar_label_size=colorbar_label_size,
		colorbar_tick_size=colorbar_tick_size,
		legend_labels=(legend_bright_label,legend_dark_label))
	LASCO={1:'C2',2:'C3'}.get(LASCO_choice)
	if LASCO is None:raise ValueError('Invalid LASCO_choice.')
	SDO_instrument={1:'HMI',2:'AIA'}.get(SDO_instrument_choice)
	if SDO_instrument is None:raise ValueError('Invalid SDO_instrument_choice.')
	LASCO_imgfolder=LASCO_imgfolder or str(Path('LASCO')/LASCO)
	final_image_folder=Path(outdir)/(f'pfss_las{LASCO}_motion_{SDO_instrument}_LC'+(f'_{output_tag}' if output_tag else ''))
	speed_bins='auto' if str(speed_bins).strip().lower()=='auto' else [float(value) for value in speed_bins.split(',')]
	speed_limits='auto' if str(speed_limits).strip().lower()=='auto' else [float(v) for v in speed_limits.split(',')]
	AR_time=AR_time or sT
	SRS_file=None if SRS_file=='' else SRS_file
	n_open=None if n_open=='' else n_open
	r_inner=None if r_inner=='' else r_inner
	r_outer=None if r_outer=='' else r_outer
	goes_pickle=None if goes_pickle=='' else goes_pickle
	goes_csv=None if goes_csv=='' else goes_csv
	blank=lambda v:None if v=='' else v
	make_frames_V1('LASCO',
		sT=sT, eT=eT, dT=dT, base_diff_DT=base_diff_DT,
		max_image_dt=max_image_dt, reference_lookback=reference_lookback, max_gap_seconds=max_gap_seconds, input_folder=basedir,
		LASCO=LASCO, LASCO_imgfolder=LASCO_imgfolder, need_LASCO_calib=need_LASCO_calib, SDO_fold=SDO_fold,
		SDO_instrument=SDO_instrument, SDO_product=SDO_product, SDO_dT=SDO_dT, disk_max_minutes=disk_max_minutes,
		download=download, helioviewer=helioviewer, pfss_needed=pfss_needed, pfss_dir=pfss_dir,
		gong_cache=gong_cache, PFSS_dT=PFSS_dT, rss=rss, nrho=nrho,
		r_seed=r_seed, n_lon=n_lon, n_lat=n_lat, focus_AR=focus_AR,
		NOAA_number=NOAA_number, AR_time=AR_time, SRS_file=SRS_file, AR_lookup_max_age=AR_lookup_max_age,
		AR_seed_spacing_deg=AR_seed_spacing_deg, trace_longARrooted_loops=trace_longARrooted_loops, AR_loop_reach_deg=None if AR_loop_reach_deg=='' else float(AR_loop_reach_deg), n_AR_open=None if n_AR_open=='' else int(n_AR_open), AR_r_seed=AR_r_seed,
		AR_closedB_col=AR_closedB_col, AR_openB_col=AR_openB_col, closed_field_color=closed_field_color, pfss_linewidth=pfss_linewidth, n_open=n_open,
		n_global_closed=n_global_closed, n_closed=n_closed, ar_half_lon=ar_half_lon, ar_half_lat=ar_half_lat,
		npix=npix, r_inner=r_inner, r_outer=r_outer,
		spoke_pa=spoke_pa, spoke_halfwidth=spoke_halfwidth, spoke_arrow_buffer_deg=spoke_arrow_buffer_deg, mask_buffer_px=mask_buffer_px,
		detect_sigma=detect_sigma, detect_floor=detect_floor, detect_min_area=detect_min_area, region_span_rsun=region_span_rsun, base_region_span_rsun=base_region_span_rsun,
		weak_bright_factor=weak_bright_factor, flow_support_radius_rsun=flow_support_radius_rsun, bright_contrast=bright_contrast,detect_smooth_px=detect_smooth_px,bright_contrast_snr=bool(bright_contrast_snr),region_min_width_rsun=float(region_min_width_rsun or 0.),region_max_aspect=None if region_max_aspect=='' else float(region_max_aspect), bright_min_area=bright_min_area,
		arrow_min_area=arrow_min_area, edge_spacing=edge_spacing, support_radius=support_radius, min_support=min_support,
		min_displacement=min_displacement, user_datacsv=user_datacsv or None,user_label=user_label,user_ylabel=user_ylabel,user_style=user_style,user_yunit=user_yunit,auto_axis_fix=auto_axis_fix,user_yscale=user_yscale,STIX_folder=STIX_folder if need_stix_flux else None,stix_band=stix_band, goes_folder=goes_folder, goes_download=goes_download,
		goes_pickle=goes_pickle, goes_csv=goes_csv, bright_border=bright_border, dark_border=dark_border,
		new_border=new_border, border_width=border_width, arrow_length_pixels=arrow_length_pixels,
		centroid_arrow_length_pixels=centroid_arrow_length_pixels, speed_bins=speed_bins, colorbar_style=colorbar_style, speed_limits=speed_limits, plot_style=plot_style,
		dpi=dpi, outdir=outdir, final_image_folder=final_image_folder,
		noise_model=noise_model, ring_step_rsun=ring_step_rsun, ring_strength=ring_strength,
		reuse_cache=blank(reuse_cache), flow_input=flow_input, flow_bin=flow_bin, use_CDAW_pngs=bool(use_CDAW_pngs), diff_panel=diff_panel, display_stretch=display_stretch,
		display_soft=display_soft, display_limit=display_limit, display_smooth_px=display_smooth_px,
		show_vectors=bool(show_velocity_vectors))
