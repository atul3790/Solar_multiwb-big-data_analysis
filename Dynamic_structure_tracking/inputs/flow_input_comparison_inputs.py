"""Settings for flow_input_comparison.py: every setting with its value, and the parameter guide.

The launcher reads this file by default (param_file in its INPUT block). To keep several
setups, copy it (e.g. one per event) and give the copy as param_file, or on the command
line: python flow_input_comparison.py my_event.py. Settings left out of a copy keep the values here.
Plain name=value lines only.
"""
#################### INPUT PARAMETER GUIDE ####################
# basedir: Folder holding motion_cache/ (e.g. <event>/LASCO_LAT_frames); outputs are saved under it.
# outdir: Folder inside basedir for flow_input_comparison.csv and .png.
# cache_a: Cache with the reference flow (usually flow_input='intensity'), relative to basedir.
# cache_b: Cache to compare (usually a copy recomputed with 'base_difference').
# regions_a: regions.csv of the frames rendered from cache_a; '' skips the region counts.
# regions_b: regions.csv of the frames rendered from cache_b; '' skips the region counts.

#################### INPUT ##################################################
basedir='/path/to/event_folder/LASCO_LAT_frames'  # Folder holding motion_cache/; outputs are saved under it
outdir='flow_input_comparison'               # inside basedir
cache_a='motion_cache/<intensity cache>'       # intensity flow (relative to basedir)
cache_b='motion_cache/<base-difference copy>'  # base-difference flow
regions_a=''                                  # regions.csv of the cache_a render; '' skips
regions_b=''                                  # regions.csv of the cache_b render; '' skips
#############################################################################
