"""Settings for make_STEREO_EUVI_overlay_frames.py: every setting with its value, and the parameter guide.

The launcher reads this file by default (param_file in its INPUT block). To keep several
setups, copy it (e.g. one per event) and give the copy as param_file, or on the command
line: python make_STEREO_EUVI_overlay_frames.py my_event.py. Settings left out of a copy keep the values here.
Plain name=value lines only.
"""
#################### INPUT PARAMETER GUIDE ####################
# basedir    : event folder; every relative path below is inside it.
# outdir     : frame folder stem; frames and MP4 go to <outdir>_<a> (a==b) or <outdir>_<a>-<b>.
# stereo_root: STEREO folder (holds STEREO_<sc>/COR2/maps and STEREO_<sc>/EUVI/<wave>).
# spacecraft : 'A' or 'B'.
# euvi_wave  : EUVI wavelength [A]: 171, 195, 284 or 304.
# euvi_dT    : EUVI download cadence [s] for get_STEREO_imgs.
# download   : True fetches missing EUVI images (get_STEREO_imgs); False uses only files on disk.
# euvi_maxdt : largest allowed COR2-EUVI time difference [s]; else no EUVI in that frame.
# sT,eT      : UTC window of COR2 images; with an 'rdiff' panel the first image is only the reference.
# panels     : list of (panel a COR2, panel b EUVI) display pairs, one movie each; each entry is
#              'rdiff' (running difference), 'bdiff' (base difference) or 'intensity'.
# base_time  : UTC of the base image for 'bdiff' (nearest COR2 image; EUVI matched to it);
#              None = first COR2 image in sT-eT.
# npix       : panel (a) grid size; half-width is the farthest COR2 pixel.
# diff_clip  : percentile setting the grey limits (|difference|, or intensity 100-p..p for log).
# disk_rsun  : half-width of the full-disk EUVI panel (b), solar radii.
# inner_r    : radius [R_sun] of the EUVI image shown inside the COR2 occulter (EUVI field ~1.6).
# occ_rsun   : COR2 pixels inside this radius [R_sun] are blanked (occulter pedestal and
#              diffraction ring in the FITS; science field starts at ~2.5).
# lc_panel   : 1 adds the light-curve panel: GOES on the left axis, STIX and/or the user CSV on
#              right axes (offset when both); 0 omits it.
# stix_dir   : STIX quick-look folder (get_STIX_LC; CSV for sT-eT reused).
# stix_bands : STIX bands, from '4-10 keV','10-15 keV','15-25 keV','25-50 keV','50-84 keV'. None: no STIX.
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
basedir='/path/to/event_folder'
outdir='STEREO_EUVI_frames/COR2_EUVI171'
stereo_root='STEREO'
spacecraft='A'
euvi_wave=171
euvi_dT=900
euvi_maxdt=600
download=True
sT='2025-05-30T07:00:00'
eT='2025-05-31T00:00:00'
panels=[('rdiff','intensity'),('rdiff','rdiff')]
base_time=None
npix=1000
diff_clip=99.
disk_rsun=1.3
inner_r=1.55
occ_rsun=2.5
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
