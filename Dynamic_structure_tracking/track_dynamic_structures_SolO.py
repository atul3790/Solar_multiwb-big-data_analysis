"""Solar Orbiter Metis dynamic-structure tracking frames: contours, edge and centroid flow arrows, PFSS, EUI disk and GOES/STIX/user light curves.

Same analysis as the STEREO launcher, from Solar Orbiter: detects bright and dark
structures in quiet-base and running difference Metis images (noise-sigma units,
ring noise profile), tracks their apparent motion with TV-L1 optical flow, and
draws them with PFSS field lines projected from Solar Orbiter's position, an EUI
disk image from the same viewpoint and the GOES/STIX/user light curves. Saves PNG
frames, an MP4, edge/centroid vector CSVs and a reusable motion cache.
Images: Metis Level 2 (MSB) and EUI Level 2 from ESA SOAR through
Multiwb_datamine.get_Metis_imgs / get_SolO_imgs; bins without public Level 2
get low-latency LL02 quick-looks (a separate product family, never mixed with L2).
Uses motion_frame_pipeline_V1.make_frames_V1('SOLO').
Settings: a parameter file (param_file below); defaults and guide in inputs/SolO_flow_inputs.py.
"""
import sys
from pathlib import Path
_core=str(Path(__file__).resolve().parent/'core')
if _core not in sys.path:sys.path.insert(0,_core)  # worker modules
from load_params import load_params
from motion_frame_pipeline_V1 import make_frames_V1


#################### INPUT ##################################################
# param_file: Python file of settings (name=value lines). The default,
#     inputs/SolO_flow_inputs.py,
#     holds every setting and the parameter guide.
#     Copy it for other setups (e.g. one per event); settings a copy
#     leaves out keep the values in inputs/. An unknown name stops the
#     run. Relative paths: current folder first, else this folder.
#     A path on the command line replaces it:
#     python track_dynamic_structures_SolO.py my_settings.py
param_file='inputs/SolO_flow_inputs.py'
#############################################################################

if __name__=='__main__':
	_here=Path(__file__).resolve().parent
	if len(sys.argv)>1:param_file=sys.argv[1]  # a path on the command line replaces param_file
	_pf=Path(param_file);_pf=(_pf if _pf.is_absolute() or _pf.exists() else _here/_pf).resolve()
	globals().update(load_params(_here/'inputs'/'SolO_flow_inputs.py',_pf));print('Settings:',_pf)
	AR_time=AR_time or sT
	if legend_size is None:legend_size=xtick_size
	_unset=[k for k in ('basedir','sT','eT','base_diff_DT') if k in globals() and ('YYYY' in str(globals()[k]) or str(globals()[k]).startswith('/path/to'))]
	if _unset:raise ValueError('Set these in the parameter file first: '+', '.join(_unset))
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
	instrument,product={1:('VLD','vl-tb'),2:('VLD','vl-pb'),3:('UVD','uv')}.get(metis_product,(None,None))
	if instrument is None:raise ValueError('metis_product must be 1, 2 or 3.')
	if Path(metis_fold).name!=product:print(f'Note: metis_fold {metis_fold} is not named {product}; downloads use that folder name as the product.')
	final_image_folder=Path(outdir)/(f'pfss_solo_Metis-{product}_motion_EUI{EUI_wave}_LC'+(f'_{output_tag}' if output_tag else ''))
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
	make_frames_V1('SOLO',
		sT=sT, eT=eT, dT=dT, base_diff_DT=base_diff_DT,
		max_image_dt=max_image_dt, reference_lookback=reference_lookback, max_gap_seconds=max_gap_seconds, input_folder=basedir,
		spacecraft='SOLO', instrument=instrument, STEREO_imgfolder=str(Path(metis_fold)/'maps'), polar=None,
		EUVI_fold=EUI_fold or None, EUVI_wave=EUI_wave, EUVI_dT=EUI_dT, disk_max_minutes=disk_max_minutes,
		download=download, helioviewer=0, pfss_needed=pfss_needed, pfss_dir=pfss_dir,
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
		min_displacement=min_displacement, user_datacsv=user_datacsv or None,user_label=user_label,user_ylabel=user_ylabel,user_style=user_style,user_yunit=user_yunit,auto_axis_fix=auto_axis_fix,user_yscale=user_yscale, goes_folder=goes_folder, goes_download=goes_download,
		goes_pickle=goes_pickle, goes_csv=goes_csv, bright_border=bright_border, dark_border=dark_border,
		new_border=new_border, border_width=border_width, arrow_length_pixels=arrow_length_pixels,
		centroid_arrow_length_pixels=centroid_arrow_length_pixels, speed_bins=speed_bins, colorbar_style=colorbar_style, speed_limits=speed_limits, plot_style=plot_style,
		dpi=dpi, outdir=outdir, final_image_folder=final_image_folder,
		noise_model=noise_model, ring_step_rsun=ring_step_rsun, ring_strength=ring_strength,
		reuse_cache=blank(reuse_cache), flow_input=flow_input, flow_bin=flow_bin, diff_panel=diff_panel, display_stretch=display_stretch,
		display_soft=display_soft, display_limit=display_limit, display_smooth_px=display_smooth_px,
		show_vectors=bool(show_velocity_vectors),
		STIX_folder=STIX_folder if need_stix_flux else None, stix_band=stix_band)
