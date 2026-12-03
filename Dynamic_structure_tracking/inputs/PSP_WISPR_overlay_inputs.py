"""Settings for make_PSP_WISPR_overlay_frames.py: every setting with its value, and the parameter guide.

The launcher reads this file by default (param_file in its INPUT block). To keep several
setups, copy it (e.g. one per event) and give the copy as param_file, or on the command
line: python make_PSP_WISPR_overlay_frames.py my_event.py. Settings left out of a copy keep the values here.
Plain name=value lines only.
"""
#################### INPUT PARAMETER GUIDE ####################
# The INPUT block below holds the settings. Paths are relative to basedir.
#
# basedir: Event folder. Every relative path below is inside it; the script can be run from
#     anywhere.
# sT: Start of the UTC event window, YYYY-MM-DDThh:mm:ss.
# eT: End of the UTC event window, later than sT.
# dT: WISPR output cadence, seconds (one frame per bin).
# detector: WISPR telescope: 'INNER' or 'OUTER'.
# img_folder: WISPR cache and download root.
# outdir: Output root for intermediate products and caches (relative to basedir).
# final_image_folder: Folder for the finished overlay + light-curve PNG frames (relative to
#     basedir).
# download: True downloads missing WISPR files through Fido/VSO.
# need_pfss: True loads (or builds) PFSS and draws the field lines.
# pfss_dir: Folder of saved PFSS snapshots (shared by all launchers and overlay makers);
#     missing snapshots are built here when downloads are allowed.
#
# PFSS parameters
# PFSS_dT: Spacing of the UTC-anchored PFSS snapshots, in HOURS. Each frame uses the nearest
#     snapshot.
# save_PFSS_maps: PFSS context maps at the sT-eT midpoint, saved in basedir as PFSS_*.png,
#     on the disk image (nearest cached one first) or a blank Stonyhurst-grid disk with the
#     AR rectangle. True or 'both', 'full' (full Sun only), 'AR' (AR only), or False (skip,
#     e.g. on reruns).
# rss: PFSS source-surface radius (Rsun) for new snapshots.
# nrho: Number of radial cells in a new PFSS model.
# r_seed: Radius (Rsun) where the global PFSS traces are seeded.
# n_lon: Longitude samples in the global PFSS seed grid.
# n_lat: Latitude samples in the global PFSS seed grid.
#
# Shell plotting
# shell_r: Radius (Rsun) of the spherical-shell wireframe drawn in the WISPR view.
# shell_grid_dlon: Degrees between shell meridians.
# shell_grid_dlat: Degrees between shell parallels.
# shell_color: Shell wireframe colour.
# shell_alpha: Shell wireframe opacity (0-1).
# shell_lw: Shell wireframe line width (points).
# observer_location: None uses the WISPR header, else JPL Horizons; a manual longitude such
#     as 'W37' is used together with observer_latitude and observer_distance_au.
# observer_latitude: Observer latitude (deg); None keeps the header or Horizons value.
# observer_distance_au: Observer distance (AU); None keeps the header or Horizons value.
# nproc: Number of parallel rendering workers; 1 runs serially. Lower it if memory is short.
# npix: Image resampled to npix x npix before drawing (display resolution only).
# dpi: Output PNG dots per inch.
# N_closed: Maximum closed PFSS loops drawn.
# closed_color: Colour of closed PFSS lines.
# open_positive_color: Colour of positive-polarity open lines.
# open_negative_color: Colour of negative-polarity open lines.
#
# Light curves
# need_GOES: True adds the light-curve panel (GOES on the left axis).
# user_datacsv: user light-curve CSV inside basedir (e.g. Fermi-LAT, radio): datetime, flux,
#     optional errors/upper limits (lc_panel). Right axis of the lower panel; None: none.
# goes_pickle: Optional cached GOES pickle; None uses goes_folder or downloads.
# goes_folder: GOES cache folder: a pickle spanning sT-eT is reused; downloads are saved
#     here.
# user_label, user_ylabel, user_yunit: legend label, axis name and unit of the user curve.
# user_style: 'points' (error bars, upper-limit arrows) or 'line' (dense series, e.g. radio).
# auto_axis_fix: True applies the GOES/STIX axis rule to the user axis (data within 1000x:
#     divided by 10^p, p=floor(log10(sqrt(ymin*ymax))), label 'name (x10^p unit)'; wider: log10
#     of the data, label 'log(name) (unit)'). False: user_yscale 'linear' or 'log', unscaled.
# need_stix_flux: True adds the STIX flux on another right axis (no STIX data before 2020); False: none.
# stix_dir, stix_bands: STIX quick-look folder and the bands drawn (e.g. ['4-10 keV','15-25 keV']).
#     GOES is always on the left axis.

#################### INPUT ##################################################
basedir='/path/to/event_folder'  # Event folder: all relative paths below live inside it
sT='YYYY-MM-DDThh:mm:ss'  # Event start, UTC
eT='YYYY-MM-DDThh:mm:ss'  # Event end, UTC
dT=600                              # WISPR output cadence in seconds
detector='INNER'                    # 'INNER' or 'OUTER'
img_folder='./PSP_WISPR'            # WISPR cache/download root
outdir='./PSP_WISPR_LAT_frames/WISPR'
final_image_folder='./PSP_WISPR_LAT_frames/pfss_wispr_LC'
download=True                       # Download missing WISPR files via Fido/VSO
need_pfss=True
pfss_dir='./PFSS'                   # Shared PFSS snapshots (same UTC epochs as the LASCO/STEREO codes)
### PFSS parameters ####
PFSS_dT=6.                          # PFSS snapshot cadence in HOURS
save_PFSS_maps=True     # PFSS maps at the sT-eT midpoint in basedir (PFSS_*.png), on the disk image or a blank Stonyhurst-grid disk: True/'both', 'full' (full Sun only), 'AR' (AR only), False (skip, no redraw)
rss=2.5
nrho=35
r_seed=1.05
n_lon=36
n_lat=18
### Shell plotting ####
shell_r=2.5                         # Rsun spherical shell radius to draw
shell_grid_dlon=20                  # deg between shell meridians
shell_grid_dlat=15                  # deg between shell parallels
shell_color='gray'
shell_alpha=0.55
shell_lw=0.6
observer_location=None              # None: use WISPR header, else JPL Horizons; manual e.g. 'W37'
observer_latitude=None              # deg; None retains header/Horizons
observer_distance_au=None           # AU; None retains header/Horizons
nproc=2                             # rendering workers
npix=1024
dpi=90
N_closed=100                        # maximum visible closed PFSS loops
closed_color='white'
open_positive_color='red'
open_negative_color='cyan'
### Light curves ####
need_GOES=True
user_datacsv='data/LAT_fluxLC.csv'       # user light-curve CSV inside basedir (Fermi-LAT, radio, ...); None: none
goes_pickle=None                    # optional cached GOES pickle
goes_folder='./GOES'                # Shared GOES cache: any pickle spanning sT-eT is reused; downloads saved here
user_label='LAT >100 MeV'
user_ylabel='LAT flux'
user_yunit='ph cm$^{-2}$ s$^{-1}$'
auto_axis_fix=True       # True: GOES/STIX axis rule; False: user_yscale as given
user_yscale='log'        # 'linear' or 'log' (auto_axis_fix=False only)
user_style='points'                # 'points' or 'line'
need_stix_flux=False               # True adds the STIX axis (no STIX before 2020)
stix_dir='SolO/STIX'               # STIX quick-look folder (get_STIX_LC; CSV for sT-eT reused)
stix_bands=['4-10 keV']            # bands drawn when need_stix_flux=True, e.g. ['4-10 keV','15-25 keV']
#############################################################################
