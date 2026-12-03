"""Settings for make_SolO_overlay_frames.py: every setting with its value, and the parameter guide.

The launcher reads this file by default (param_file in its INPUT block). To keep several
setups, copy it (e.g. one per event) and give the copy as param_file, or on the command
line: python make_SolO_overlay_frames.py my_event.py. Settings left out of a copy keep the values here.
Plain name=value lines only.
"""
#################### INPUT PARAMETER GUIDE ####################
# basedir    : event folder; every relative path below is inside it.
# outdir     : frame folder stem; frames and movie go to <outdir>_<metis_mode>-<eui_mode>/.
# metis_dir  : Metis L2 FITS folder (e.g. from Multiwb_datamine.get_Metis_imgs).
# eui_dir    : EUI FITS folder; nearest missing files are downloaded here
#              when download=True.
# download   : True fetches missing EUI files from SOAR; False uses only files on disk.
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
download=True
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
