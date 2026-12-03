"""STEREO COR2 + HI1 dynamic-structure tracking frames (one difference panel + GOES/STIX/user light curves).

Same products as track_dynamic_structures_STEREO.py (contours, edge and
centroid velocity arrows, PFSS, EUVI disk, light curves, CSVs, MP4), but the
flow field is COR2 joined with HI1 on one helioprojective grid, and only one
difference panel is drawn (diff_panel='base' or 'running'). diff_panel='both' builds the
cache once and saves base and running frames in two folders (output_tag + '_bdiff' / '_rdiff').

HI1 comes from Multiwb_datamine.get_STEREO_imgs(instruments=['HI1']):
Level-1 (local UKSSDC files) -> Helioviewer (no HI source) -> Level-0.5 (SSC).
COR2 uses one product family, the first of Level-1, Helioviewer, Level-0.5 covering
more than half of the slots; helioviewer=0 excludes Helioviewer.
Each instrument is differenced against itself and divided by its own noise
scale, so detect_floor and bright_contrast below are in noise (sigma) units.
Settings: a parameter file (param_file below); defaults and guide in inputs/COR2_HI1_flow_inputs.py.
"""
import sys
from pathlib import Path
_core=str(Path(__file__).resolve().parent/'core')
if _core not in sys.path:sys.path.insert(0,_core)  # worker modules
from load_params import load_params
from combined_frame_pipeline import make_combined_frames


#################### INPUT ##################################################
# param_file: Python file of settings (name=value lines). The default,
#     inputs/COR2_HI1_flow_inputs.py,
#     holds every setting and the parameter guide.
#     Copy it for other setups (e.g. one per event); settings a copy
#     leaves out keep the values in inputs/. An unknown name stops the
#     run. Relative paths: current folder first, else this folder.
#     A path on the command line replaces it:
#     python track_dynamic_structures_STEREO_COR2_HI1.py my_settings.py
param_file='inputs/COR2_HI1_flow_inputs.py'
#############################################################################

if __name__=='__main__':
	_here=Path(__file__).resolve().parent
	if len(sys.argv)>1:param_file=sys.argv[1]  # a path on the command line replaces param_file
	_pf=Path(param_file);_pf=(_pf if _pf.is_absolute() or _pf.exists() else _here/_pf).resolve()
	globals().update(load_params(_here/'inputs'/'COR2_HI1_flow_inputs.py',_pf));print('Settings:',_pf)
	AR_time=AR_time or sT
	if legend_size is None:legend_size=xtick_size
	_unset=[k for k in ('basedir','sT','eT','base_diff_DT') if k in globals() and ('YYYY' in str(globals()[k]) or str(globals()[k]).startswith('/path/to'))]
	if _unset:raise ValueError('Set these in the parameter file first: '+', '.join(_unset))
	if save_PFSS_maps:  # AR + full-Sun PFSS maps at the sT-eT midpoint, saved in basedir
		import solar_overlay as _so;from astropy.time import Time as _T
		try:_so.pfss_context_maps((_T(sT)+(_T(eT)-_T(sT))/2).isot,'STEREO-'+{1:'A',2:'B'}.get(spacecraft_choice,'A'),'EUVI' if EUVI_fold else None,EUVI_wave,img_folder=STEREO_root,basedir=basedir,pfss_dir=pfss_dir,rss=rss,nrho=nrho,r_seed=r_seed,n_lon=n_lon,n_lat=n_lat,PFSS_dT=PFSS_dT or 6.,gong_cache=gong_cache,SRS_folder=SRS_file,closed_field_color=closed_field_color,NOAA_number=NOAA_number if focus_AR else None,ar_half_lon=ar_half_lon,ar_half_lat=ar_half_lat,AR_seed_spacing_deg=AR_seed_spacing_deg,trace_longARrooted_loops=bool(trace_longARrooted_loops),AR_r_seed=AR_r_seed,n_closed=n_closed,n_AR_open=None if n_AR_open in ('',None) or n_AR_open!=n_AR_open else int(n_AR_open),n_global_closed=n_global_closed,AR_closedB_col=AR_closedB_col,AR_openB_col=AR_openB_col,maps='both' if save_PFSS_maps is True else save_PFSS_maps,max_image_dt=float(disk_max_minutes or 60)*60,AR_loop_reach_deg=None if AR_loop_reach_deg=='' else float(AR_loop_reach_deg))
		except Exception as exc:print('PFSS maps not saved:',exc)
	plot_style=dict(xlabel=xlabel,ylabel=ylabel,xticks=xticks,yticks=yticks,
		xlabel_size=xlabel_size,ylabel_size=ylabel_size,xtick_size=xtick_size,ytick_size=ytick_size,
		title=title,title_size=title_size,subtitle_size=subtitle_size,base_title=base_title,
		running_title=running_title,panel_title_size=panel_title_size,legend=legend,legend_loc=legend_loc,
		legend_size=legend_size,colorbar_label=colorbar_label,colorbar_label_size=colorbar_label_size,
		colorbar_tick_size=colorbar_tick_size,legend_labels=(legend_bright_label,legend_dark_label))
	spacecraft={1:'A',2:'B'}.get(spacecraft_choice)
	if spacecraft is None:raise ValueError('Invalid spacecraft_choice.')
	name=lambda p,tag:Path(outdir)/(f'pfss_stereo{spacecraft}_COR2_HI1_motion_{p}_EUVI{EUVI_wave}_LC'+(f'_{tag}' if tag else ''))
	if str(diff_panel).lower()=='both':  # one folder per panel: <output_tag>_bdiff, <output_tag>_rdiff
		final_image_folder={p:name(p,(f'{output_tag}_' if output_tag else '')+s) for p,s in (('base','bdiff'),('running','rdiff'))}
	else:final_image_folder=name(diff_panel,output_tag)
	blank=lambda v:None if v=='' else v
	make_combined_frames(diff_panel=diff_panel,STEREO_root=STEREO_root,spacecraft=spacecraft,
		sT=sT,eT=eT,dT=dT,base_diff_DT=base_diff_DT,max_image_dt=max_image_dt,
		reference_lookback=reference_lookback,max_gap_seconds=max_gap_seconds,input_folder=basedir,
		download=download,helioviewer=helioviewer,
		hi_max_image_dt=hi_max_image_dt,hi_lookback=hi_lookback,hi_max_gap=hi_max_gap,
		hi_star_filter_px=hi_star_filter_px,hi_edge_px=hi_edge_px,seam_rsun=blank(seam_rsun),
		npix=npix,r_inner=blank(r_inner),r_outer=blank(r_outer),spoke_pa=spoke_pa,
		spoke_halfwidth=spoke_halfwidth,spoke_arrow_buffer_deg=spoke_arrow_buffer_deg,
		EUVI_fold=blank(EUVI_fold),EUVI_wave=EUVI_wave,EUVI_dT=EUVI_dT,disk_max_minutes=disk_max_minutes,
		pfss_needed=pfss_needed,pfss_dir=pfss_dir,gong_cache=gong_cache,PFSS_dT=PFSS_dT,
		rss=rss,nrho=nrho,r_seed=r_seed,n_lon=n_lon,n_lat=n_lat,
		noise_model=noise_model,ring_step_rsun=ring_step_rsun,ring_strength=ring_strength,hi_flow_clean=bool(hi_flow_clean),reuse_cache=blank(reuse_cache),flow_input=flow_input,
		user_datacsv=user_datacsv or None,user_label=user_label,user_ylabel=user_ylabel,user_style=user_style,user_yunit=user_yunit,auto_axis_fix=auto_axis_fix,user_yscale=user_yscale,STIX_folder=STIX_folder if need_stix_flux else None,stix_band=stix_band,goes_folder=goes_folder,goes_download=goes_download,
		goes_pickle=blank(goes_pickle),goes_csv=blank(goes_csv),outdir=outdir,final_image_folder=final_image_folder,
		# Settings passed straight to track_coronagraph_flows.render_frames
		focus_AR=focus_AR,NOAA_number=NOAA_number,AR_time=AR_time or sT,SRS_file=blank(SRS_file),
		AR_lookup_max_age=AR_lookup_max_age,ar_seed_spacing_deg=AR_seed_spacing_deg,ar_long_loops=bool(trace_longARrooted_loops),ar_loop_reach_deg=None if AR_loop_reach_deg=='' else float(AR_loop_reach_deg),n_AR_open=None if n_AR_open=='' else int(n_AR_open),AR_r_seed=AR_r_seed,
		AR_closedB_col=AR_closedB_col,AR_openB_col=AR_openB_col,closed_field_color=closed_field_color,
		pfss_linewidth=pfss_linewidth,plot_style=plot_style,n_open=blank(n_open),
		n_global_closed=n_global_closed,n_closed=n_closed,ar_half_lon=ar_half_lon,ar_half_lat=ar_half_lat,
		ar_half_box_arcsec=None,mask_buffer_px=mask_buffer_px,
		detect_sigma=detect_sigma,detect_floor=detect_floor,detect_min_area=detect_min_area,
		region_span_rsun=region_span_rsun,base_region_span_rsun=base_region_span_rsun,
		weak_bright_factor=weak_bright_factor,flow_support_radius_rsun=flow_support_radius_rsun,
		bright_contrast=bright_contrast,detect_smooth_px=detect_smooth_px,bright_contrast_snr=bool(bright_contrast_snr),region_min_width_rsun=float(region_min_width_rsun or 0.),region_max_aspect=None if region_max_aspect=='' else float(region_max_aspect),bright_min_area=bright_min_area,arrow_min_area=arrow_min_area,
		edge_spacing=edge_spacing,support_radius=support_radius,min_support=min_support,
		min_displacement=min_displacement,bright_border=bright_border,dark_border=dark_border,
		new_border=new_border,border_width=border_width,arrow_length_pixels=arrow_length_pixels,
		centroid_arrow_length_pixels=centroid_arrow_length_pixels,
		speed_bins='auto' if str(speed_bins).strip().lower()=='auto' else [float(v) for v in speed_bins.split(',')],colorbar_style=colorbar_style,speed_limits='auto' if str(speed_limits).strip().lower()=='auto' else [float(v) for v in speed_limits.split(',')],dpi=dpi,display_limit=display_limit,
		display_stretch=display_stretch,display_soft=display_soft,display_smooth_px=display_smooth_px,show_vectors=bool(show_velocity_vectors))
