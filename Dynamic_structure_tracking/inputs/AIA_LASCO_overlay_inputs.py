"""Settings for make_AIA_LASCO_overlay_frames.py: every setting with its value, and the parameter guide.

The launcher reads this file by default (param_file in its INPUT block). To keep several
setups, copy it (e.g. one per event) and give the copy as param_file, or on the command
line: python make_AIA_LASCO_overlay_frames.py my_event.py. Settings left out of a copy keep the values here.
Plain name=value lines only.
"""
#################### INPUT PARAMETER GUIDE ####################
# basedir    : event folder; every relative path below is inside it.
# outdir     : frame folder stem; frames and MP4 go to <outdir>_<panels tag>/ (see panels).
# lasco_dir  : LASCO C2 (or C3) FITS folder, e.g. LASCO/C2/maps from get_LASCO_imgs.
# aia_dir    : folder for the JSOC AIA synoptic FITS (1k, level 1.5); missing ones are downloaded
#              when download=True.
# download   : True fetches missing AIA synoptic files; False uses only files on disk.
# aia_wave   : AIA wavelength [A], e.g. 94, 131, 171, 193, 211, 304, 335.
# sT,eT      : UTC window of LASCO images; with an 'rdiff' panel the first image is only the reference.
# panels     : list of (panel a LASCO, panel b AIA) display pairs, one movie each; each entry is
#              'rdiff' (running difference), 'bdiff' (base difference) or 'intensity'.
#              Output: <outdir>_<a> if a==b, else <outdir>_<a>-<b>.
# base_time  : UTC of the base image for 'bdiff' (nearest LASCO image; AIA matched to it);
#              None = first LASCO image in sT-eT.
# npix       : panel (a) grid size; half-width is the farthest LASCO pixel.
# diff_clip  : percentile setting the grey limits (|difference|, or intensity 100-p..p for log).
# disk_rsun  : half-width of the full-disk AIA panel (b), solar radii.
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
outdir='LASCO_AIA_frames/C2_AIA94'
lasco_dir='LASCO/C2/maps'
aia_dir='SDO/AIA/94_synoptic'
aia_wave=94
download=True
sT='2025-05-30T07:00:00'
eT='2025-05-31T00:00:00'
panels=[('rdiff','rdiff'),('intensity','intensity')]
base_time=None
npix=1000
diff_clip=99.
disk_rsun=1.3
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
