"""Settings for make_LASCO_overlay_frames.py: every setting with its value, and the parameter guide.

The launcher reads this file by default (param_file in its INPUT block). To keep several
setups, copy it (e.g. one per event) and give the copy as param_file, or on the command
line: python make_LASCO_overlay_frames.py my_event.py. Settings left out of a copy keep the values here.
Plain name=value lines only.
"""
#################### INPUT PARAMETER GUIDE ####################
# The INPUT block below holds the settings. Paths are relative to basedir.
#
# basedir: Event folder. Every relative path below is inside it; the script can be run from
#     anywhere.
# sT: Start of the UTC event window, YYYY-MM-DDThh:mm:ss.
# eT: End of the UTC event window, later than sT.
# dT: LASCO and output frame cadence, seconds.
# SDO_dT: AIA/HMI download and coverage cadence, seconds.
# diff_type: 'running_diff' (each image minus its predecessor) or 'base_diff' (minus the
#     image nearest base_diff_DT).
# first_frame_intensity: True draws the first frame as plain LASCO intensity (no reference
#     needed); False makes it a difference too (a predecessor before sT is fetched for
#     running_diff).
# base_diff_DT: Quiet base-reference UTC, used only for diff_type='base_diff'.
# LASCO: Coronagraph: 'C2' or 'C3'.
# LASCO_imgfolder: LASCO image database folder, searched recursively; missing images are
#     saved here.
# SDO_fold: SDO image database root, searched recursively.
# SDO_instrument: 'AIA' or 'HMI': the one disk image overlaid.
# SDO_product: AIA wavelength (94, 171, 193, ...) or HMI 'magnetogram' / 'continuum'.
# pfss_dir: Folder of saved PFSS snapshots (shared by all launchers and overlay makers);
#     missing snapshots are built here when downloads are allowed.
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
# goes_pickle: Explicit GOES pickle (Time, Flux); None uses goes_folder or downloads.
# goes_folder: GOES cache folder: a pickle spanning sT-eT is reused; downloads are saved
#     here.
# SRS_folder: NOAA SRS reports folder: read first, downloads saved here (shared with the
#     other overlay makers and the flow launchers).
# outdir: Output root for intermediate products and caches (relative to basedir).
# final_image_folder: Folder for the finished overlay + light-curve PNG frames (relative to
#     basedir).
# need_LASCO_calib: Retrieval order for missing LASCO images: True = Level-1 -> Helioviewer
#     -> Level-0.5; False = Level-1 -> Level-0.5 -> Helioviewer. Files already on disk are
#     used as they are.
# download: True fills missing LASCO/SDO images and PFSS snapshots; False uses only the files
#     already on disk (missing PFSS snapshots then stop the run).
# nproc: Number of parallel rendering workers; 1 runs serially. Lower it if memory is short.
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
# INPUT for AR region - focussed PFSS line drawing
# focus_AR: True adds the AR-rooted PFSS traces around NOAA_number; False draws global PFSS
#     only.
# NOAA_number: Full NOAA active-region number, e.g. 14100 (used when focus_AR is True); the
#     AR position is read from NOAA SRS reports.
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
#
# PFSS plot making input parameters
# AR_closedB_col: Colour of closed AR-rooted lines.
# AR_openB_col: Colour of open AR-rooted lines (both polarities).
# closed_field_color: Colour of global closed PFSS lines.
# n_open: Maximum global open PFSS traces drawn, evenly spread (as in the flow frames); ''
#     draws all.
# n_global_closed: Number of global closed PFSS loops drawn.
# n_closed: Maximum AR closed loops drawn (tallest first with trace_longARrooted_loops=1);
#     np.nan draws all.
# n_AR_open: Maximum open AR lines drawn, spread evenly; np.nan draws all.
# max_image_dt: Largest offset (s) between a target time and the LASCO image used for it.
# reference_lookback: Window (s) before sT searched for the first frame's predecessor
#     (running_diff).
# npix: Image resampled to npix x npix before drawing (display resolution only).
# dpi: Output PNG dots per inch.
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
dT=600                             # LASCO and output frame cadence, seconds
SDO_dT=7200                        # AIA/HMI download and coverage cadence, seconds
diff_type='base_diff'            # 'running_diff' or 'base_diff'
first_frame_intensity=False        # True: first frame is actual LASCO; False: difference
base_diff_DT='YYYY-MM-DDThh:mm:ss'  # Quiet base-difference reference, UTC, at or before sT
LASCO='C3'						# Which LASCO coronagraph to use
LASCO_imgfolder='./LASCO/C3'    # Path to LASCO database within which C2 image folder either exist or should be save into, searched recursively
SDO_fold='./SDO'                     # SDO database root, searched recursively
SDO_instrument='HMI'               # 'AIA' or 'HMI': ONE overlaid image
SDO_product='magnetogram'          # AIA: 94,171,...; HMI: 'continuum'/'magnetogram'
pfss_dir='./PFSS'    # Saved core build_pfss output
user_datacsv='data/LAT_fluxLC.csv'
goes_pickle=None                    # Existing module GOES .p, or None to fetch/cache
goes_folder='./GOES'  # GOES cache: read if present, downloads saved here
user_label='LAT >100 MeV'
user_ylabel='LAT flux'
user_yunit='ph cm$^{-2}$ s$^{-1}$'
auto_axis_fix=True       # True: GOES/STIX axis rule; False: user_yscale as given
user_yscale='log'        # 'linear' or 'log' (auto_axis_fix=False only)
user_style='points'                # 'points' or 'line'
need_stix_flux=False               # True adds the STIX axis (no STIX before 2020)
stix_dir='SolO/STIX'               # STIX quick-look folder (get_STIX_LC; CSV for sT-eT reused)
stix_bands=['4-10 keV']            # bands drawn when need_stix_flux=True, e.g. ['4-10 keV','15-25 keV']
SRS_folder='./NOAA_SRS'  # NOAA SRS reports: read here, downloads saved here (shared with STEREO and flow codes)
outdir='./LASCO_LAT_frames'
final_image_folder='./LASCO_LAT_frames/pfss_lasC3bd_HMI_LC' # Final overlay + light-curve PNG destination
need_LASCO_calib=True                # Retrieval preference for missing LASCO images
download=True                      # Fill missing images / PFSS snapshots; False: files on disk only

nproc=4                           # Number of parallel workers; 1 runs serially

### PFSS parameters ####
PFSS_dT=6                          # PFSS snapshot cadence, HOURS
save_PFSS_maps=True     # PFSS maps at the sT-eT midpoint in basedir (PFSS_*.png), on the disk image or a blank Stonyhurst-grid disk: True/'both', 'full' (full Sun only), 'AR' (AR only), False (skip, no redraw)
rss= 2.5
nrho=35
r_seed=1.05
n_lon=36
n_lat=18
#############
### INPUT for AR region - focussed PFSS line drawing ####
focus_AR=True                      # True: add AR traces; False: global PFSS only
NOAA_number=None  # Set the NOAA active-region number (e.g. 11402) when focus_AR is on
AR_time=''  # UTC epoch for the NOAA lookup; blank uses sT
ar_half_lon=12.          # AR rectangle half-width in longitude, deg (Stonyhurst, about the NOAA centre)
ar_half_lat=12.          # AR rectangle half-width in latitude, deg
AR_seed_spacing_deg=1.   # Seed spacing over the AR rectangle, deg (+-12 deg at 1 deg = 25 x 25 seeds)
trace_longARrooted_loops=1 # 1: loops with one footpoint in the rectangle (large AR loops kept); 0: both footpoints inside
AR_loop_reach_deg=50.   # Closed AR loops need both ends within this distance (deg on the Sun) of the NOAA centre: keeps AR-quiet Sun and AR-AR connectors, drops longer PFSS loops (e.g. to the polar caps); '' = no limit
AR_r_seed=1.01                      # Radius in solar radii, for low closed loops
########
### PFSS plot making input parameters 
AR_closedB_col='lime'               # Closed AR-seeded lines (focus_AR=True)
AR_openB_col='magenta'              # Open AR-seeded lines, both polarities
closed_field_color='white'         # Matplotlib colour for closed PFSS lines
n_open=30                # Max global open PFSS traces drawn, evenly spread (as in the flow frames); '' draws all
n_global_closed=20       # Global closed PFSS loops drawn
n_closed=30              # Max AR closed loops drawn (tallest first with trace_longARrooted_loops=1); np.nan: all
n_AR_open=5              # Max open AR field lines drawn (magenta), spread evenly; np.nan: all
max_image_dt=600                     # Maximum image offset from target, seconds
reference_lookback=3600              # Pre-sT predecessor search window, seconds
npix=1024
dpi=90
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
