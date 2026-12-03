"""Settings for make_STEREO_overlay_frames.py: every setting with its value, and the parameter guide.

The launcher reads this file by default (param_file in its INPUT block). To keep several
setups, copy it (e.g. one per event) and give the copy as param_file, or on the command
line: python make_STEREO_overlay_frames.py my_event.py. Settings left out of a copy keep the values here.
Plain name=value lines only.
"""
#################### INPUT PARAMETER GUIDE ####################
# The INPUT block below holds the settings. Paths are relative to basedir.
#
# basedir: Event folder. Every relative path below is inside it; the script can be run from
#     anywhere.
# sT: Start of the UTC event window, YYYY-MM-DDThh:mm:ss.
# eT: End of the UTC event window, later than sT.
# dT: COR image and output frame cadence, seconds.
# spacecraft: 'A' or 'B'.
# instrument: 'COR1' or 'COR2'.
# EUVI_needed: True overlays one non-differenced EUVI channel on the disk.
# EUVI_wave: EUVI channel: 171, 195, 284 or 304 Angstrom.
# EUVI_dT: EUVI download cadence, seconds. The overlay uses the closest available EUVI
#     image, without a time cutoff.
# EUVI_radius: Visible EUVI radius in solar radii (up to 1.7).
# EUVI_BW: True shows EUVI in greyscale; False in the standard channel colours.
# polar: COR1 polarizer angle (0, 120 or 240) of the single-polarizer FITS; ignored for
#     COR2.
# img_folder: STEREO database root (files in STEREO_<sc>/<instrument>), given to
#     get_STEREO_imgs.
# outdir: Output root for intermediate products and caches (relative to basedir).
# final_image_folder: Folder for the finished overlay + light-curve PNG frames (relative to
#     basedir).
# need_GOES: True adds the GOES curve to the lower panel.
# user_datacsv: user light-curve CSV inside basedir (e.g. Fermi-LAT, radio): datetime, flux,
#     optional errors/upper limits (lc_panel). Right axis of the lower panel; None: none.
# user_label, user_ylabel, user_yunit: legend label, axis name and unit of the user curve.
# user_style: 'points' (error bars, upper-limit arrows) or 'line' (dense series, e.g. radio).
# auto_axis_fix: True applies the GOES/STIX axis rule to the user axis (data within 1000x:
#     divided by 10^p, p=floor(log10(sqrt(ymin*ymax))), label 'name (x10^p unit)'; wider: log10
#     of the data, label 'log(name) (unit)'). False: user_yscale 'linear' or 'log', unscaled.
# need_stix_flux: True adds the STIX flux on another right axis (no STIX data before 2020); False: none.
# stix_dir, stix_bands: STIX quick-look folder and the bands drawn (e.g. ['4-10 keV','15-25 keV']).
#     GOES is always on the left axis.
# goes_pickle: Optional GOES pickle (Time, Flux), e.g. the LASCO one; None uses goes_folder
#     or downloads.
# goes_folder: GOES cache: read if present, downloads saved here. None: <outdir>/GOES.
# diff_type: 'running_diff', 'base_diff' or 'intensity'.
# first_frame_intensity: True draws the first frame as intensity (no reference needed);
#     False makes it a difference too.
# base_diff_DT: Quiet base-reference UTC, used only for diff_type='base_diff'.
# reference_search: Window (s) searched for the reference image (predecessor or base).
# download: True fills missing image bins and PFSS snapshots.
# helioviewer: True also saves/uses the original Helioviewer JP2 previews where science FITS
#     are missing.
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
# Active-region PFSS tracing
# focus_AR: True adds the AR-rooted PFSS traces around NOAA_number; False draws global PFSS
#     only.
# NOAA_number: Full NOAA active-region number, e.g. 14100 (used when focus_AR is True); the
#     AR position is read from NOAA SRS reports.
# SRS_file: Optional local NOAA SRS report file for offline use; None reads SRS_folder.
# SRS_folder: NOAA SRS reports folder: read first, downloads saved here (shared with the
#     other overlay makers and the flow launchers).
# AR_lookup_max_age: Largest age (hours) of the NOAA region summary used for the AR
#     position.
# AR_lon: Optional manual AR Stonyhurst longitude (deg, west +), used with AR_lat instead of
#     NOAA_number.
# AR_lat: Optional manual AR Stonyhurst latitude (deg, north +).
# AR_time: UTC epoch for the NOAA lookup (and for a manual AR_lon/AR_lat); usually sT.
# ar_half_lon: AR rectangle half-width in Stonyhurst longitude, degrees about the NOAA
#     centre. Field lines are seeded over the rectangle.
# ar_half_lat: AR rectangle half-width in Stonyhurst latitude, degrees.
# AR_seed_spacing_deg: Seed spacing over the AR rectangle, degrees (+-12 deg at 1 deg = 25 x
#     25 seeds). AR lines are cached per PFSS snapshot (AR_field_lines_rooted.npz, shared
#     with the flow frames) and retraced when the rectangle or spacing changes.
# trace_longARrooted_loops: 1 keeps closed loops with one footpoint in the rectangle (large
#     AR-rooted loops, tallest first); 0 needs both footpoints inside.
# AR_loop_reach_deg: Closed AR loops are drawn only if both ends lie within this distance
#     (degrees on the Sun) of the NOAA centre; keeps AR-quiet Sun and AR-AR connectors,
#     drops longer loops (e.g. to the polar caps). '' = no limit.
# AR_r_seed: Start radius (Rsun) of the AR traces; low, for small closed loops.
# n_closed: Maximum AR closed loops drawn (tallest first with trace_longARrooted_loops=1);
#     np.nan draws all.
# n_AR_open: Maximum open AR lines drawn, spread evenly; np.nan draws all.
# AR_closedB_col: Colour of closed AR-rooted lines.
# AR_openB_col: Colour of open AR-rooted lines (both polarities).
# observer_location: None uses the image header, then JPL Horizons; 'W37' / 'E37' overrides
#     the Stonyhurst longitude. No image pixels are rotated to fake another observer.
# observer_latitude: Observer latitude (deg); None keeps the header or Horizons value.
# observer_distance_au: Observer distance (AU); None keeps the header or Horizons value.
# nproc: Number of parallel rendering workers; 1 runs serially. Lower it if memory is short.
# npix: Image resampled to npix x npix before drawing (display resolution only).
# dpi: Output PNG dots per inch.
# n_open: Maximum global open PFSS traces drawn, evenly spread (as in the flow frames); ''
#     draws all.
# n_global_closed: Number of global closed PFSS loops drawn.
# closed_color: Colour of global closed PFSS lines.
#
# Plot labels and sizes (points), as in the dynamic-structure tracking frames
# pfss_linewidth: Line width in points for all PFSS lines.
# xlabel: x-axis label (Matplotlib mathtext allowed).
# ylabel: y-axis label.
# xticks: x tick values in solar radii; None uses ticks every 10 (or 5) Rsun inside
#     symmetric limits rounded out to 10 or 5 Rsun.
# yticks: y tick values in solar radii; None as for xticks.
# xlabel_size: Font size (points) of the x-axis label.
# ylabel_size: Font size (points) of the y-axis label.
# xtick_size: Font size (points) of the x tick labels.
# ytick_size: Font size (points) of the y tick labels.

#################### INPUT ##################################################
basedir='/path/to/event_folder'  # Event folder: all relative paths below live inside it
sT='YYYY-MM-DDThh:mm:ss'  # Event start, UTC
eT='YYYY-MM-DDThh:mm:ss'  # Event end, UTC
dT=600                             # COR images/output cadence, seconds
spacecraft='A'                     # 'A' or 'B'
instrument='COR2'                  # 'COR1' or 'COR2'
EUVI_needed=True                   # Overlay ONE non-differenced EUVI channel
EUVI_wave=195                      # 171,195,284 or 304 Angstrom
EUVI_dT=7200                       # EUVI cache/download cadence, seconds
EUVI_radius=1.3                    # Visible EUVI radius in solar radii
EUVI_BW=False                     # True: display EUVI in grayscale; False: standard channel colors
polar=0                            # COR1 single-polarizer FITS: 0,120,240
img_folder='./STEREO'               # STEREO database ROOT (files in STEREO_<sc>/<instrument>), given to get_STEREO_imgs
outdir='./STEREO_LAT_frames'
final_image_folder='./STEREO_LAT_frames/pfss_Cor2bd_E195_LC'
need_GOES=True
user_datacsv='data/LAT_fluxLC.csv'  # Same Fermi-LAT file used by LASCO script
goes_pickle=None                  # Optional LASCO GOES derivative .p (Time,Flux); None: STEREO GOES cache/Fido
goes_folder='./GOES'  # GOES cache: read if present, downloads saved here. None: <outdir>/GOES
user_label='LAT >100 MeV'
user_ylabel='LAT flux'
user_yunit='ph cm$^{-2}$ s$^{-1}$'
auto_axis_fix=True       # True: GOES/STIX axis rule; False: user_yscale as given
user_yscale='log'        # 'linear' or 'log' (auto_axis_fix=False only)
user_style='points'                # 'points' or 'line'
need_stix_flux=False               # True adds the STIX axis (no STIX before 2020)
stix_dir='SolO/STIX'               # STIX quick-look folder (get_STIX_LC; CSV for sT-eT reused)
stix_bands=['4-10 keV']            # bands drawn when need_stix_flux=True, e.g. ['4-10 keV','15-25 keV']

diff_type='base_diff'            # 'running_diff', 'base_diff', 'intensity'
first_frame_intensity=False
base_diff_DT='YYYY-MM-DDThh:mm:ss'  # Quiet base-difference reference, UTC, at or before sT
reference_search=3600              # Bounded reference-search window, seconds
download=True                     # Fill missing image bins / PFSS snapshots
helioviewer=True                   # Save/use separate original JP2 previews
need_pfss=True
pfss_dir='./PFSS'  # Reuse the same existing 3D PFSS database

### PFSS parameters ####
PFSS_dT=6.                         # PFSS snapshot cadence, HOURS
save_PFSS_maps=True     # PFSS maps at the sT-eT midpoint in basedir (PFSS_*.png), on the disk image or a blank Stonyhurst-grid disk: True/'both', 'full' (full Sun only), 'AR' (AR only), False (skip, no redraw)
rss= 2.5
nrho=35
r_seed=1.05
n_lon=36
n_lat=18

### Active-region PFSS tracing ####
focus_AR=True                    # True: add AR-seeded traces
NOAA_number=None  # Set the NOAA active-region number (e.g. 11402) when focus_AR is on
SRS_file=None                      # Optional local NOAA SRS text file for offline use
SRS_folder='./NOAA_SRS'            # NOAA SRS reports: read here, downloads saved here (shared with LASCO and flow codes)
AR_lookup_max_age=36               # Maximum age (hours) for the NOAA region summary location
AR_lon=None                        # Optional manual Stonyhurst longitude (deg, west + / east -)
AR_lat=None                        # Optional manual Stonyhurst latitude (deg, north + / south -)
AR_time=''  # UTC epoch for the NOAA lookup; blank uses sT
ar_half_lon=12.          # AR rectangle half-width in longitude, deg (Stonyhurst, about the NOAA centre)
ar_half_lat=12.          # AR rectangle half-width in latitude, deg
AR_seed_spacing_deg=1.   # Seed spacing over the AR rectangle, deg (+-12 deg at 1 deg = 25 x 25 seeds)
trace_longARrooted_loops=1 # 1: loops with one footpoint in the rectangle (large AR loops kept); 0: both footpoints inside
AR_loop_reach_deg=50.   # Closed AR loops need both ends within this distance (deg on the Sun) of the NOAA centre: keeps AR-quiet Sun and AR-AR connectors, drops longer PFSS loops (e.g. to the polar caps); '' = no limit
AR_r_seed=1.01           # AR trace start radius, Rsun
n_closed=30              # Max AR closed loops drawn (tallest first with trace_longARrooted_loops=1); np.nan: all
n_AR_open=5              # Max open AR field lines drawn (magenta), spread evenly; np.nan: all
AR_closedB_col='lime'
AR_openB_col='magenta'

observer_location=None            # None: Spacecraft location longitude w.r.t Earth-facing solar disk longitude, else JPL Horizons.
									# observer_location='W36.785'       # Manual Stonyhurst longitude: W positive
observer_latitude=None             # Degrees; None retains header/Horizons value
observer_distance_au=None          # AU; None retains header/Horizons value
nproc=2                           # Rendering workers; avoid high memory use
npix=1024
dpi=90
n_open=30                # Max global open PFSS traces drawn, evenly spread (as in the flow frames); '' draws all
n_global_closed=20       # Global closed PFSS loops drawn
closed_color='white'
#### Plot labels and sizes (points), as in the dynamic-structure tracking frames ####
pfss_linewidth=1.5 # Width in points for all PFSS lines.
xlabel=r'Solar X ($R_\odot$)'
ylabel=r'Solar Y ($R_\odot$)'
xticks=None # Solar radii; None keeps instrument defaults.
yticks=None # Solar radii; None keeps instrument defaults.
xlabel_size=18
ylabel_size=18
xtick_size=15
ytick_size=15
#############################################################################
