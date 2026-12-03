"""STEREO COR2 frames with the EUVI disk inside the occulter, a full-disk EUVI panel and a
light-curve panel (GOES; STIX and/or a user CSV), plus an MP4 per (panel a, panel b) display pair.

Same layout and display options as make_AIA_LASCO_overlay_frames, whose make_frames does the
drawing: (a) COR2 with EUVI (intensity) filling the occulter, (b) the EUVI full disk, (c) GOES XRS-B
with STIX quick-look bands and/or a user CSV over the whole window in Earth light-arrival UT, with a dotted
line at each frame time shifted from STEREO to Earth by (Earth-Sun - STEREO-Sun distance)/c.
Each of (a) and (b) is 'rdiff' (running difference), 'bdiff' (base difference at base_time) or
'intensity'. COR2 and EUVI share the observer, so they are aligned by helioprojective angle.
COR2: total-brightness FITS in <stereo_root>/STEREO_<sc>/COR2/maps (Multiwb_datamine.
get_STEREO_imgs); only the full-resolution images are used (256-px beacon-type images are
dropped so running differences do not mix resolutions); DN are divided by EXPTIME.
EUVI: get_STEREO_imgs fills <stereo_root>/STEREO_<sc>/EUVI/<wave>/ at euvi_dT cadence (cached
files reused); the image nearest each COR2 time within euvi_maxdt is used, in DN/s.
Dependencies: numpy, matplotlib, astropy, sunpy, scipy, pandas, FFmpeg; Solar_data_mining on
PYTHONPATH. Importing this file defines the INPUT values and functions only; nothing runs.
Importable: cor_files, nearest (make_frames and fits_times come from make_AIA_LASCO_overlay_frames).
Settings: a parameter file (param_file below); defaults and guide in inputs/STEREO_EUVI_overlay_inputs.py.
"""
import sys
from pathlib import Path
_core=str(Path(__file__).resolve().parent/'core')
if _core not in sys.path:sys.path.insert(0,_core)  # worker modules
from load_params import load_params
import os,warnings
import numpy as np
import astropy.units as u
from astropy.io import fits
from astropy.time import Time
from make_AIA_LASCO_overlay_frames import fits_times,make_frames
from make_SolO_overlay_frames import light_curves
from track_coronagraph_flows import write_mp4


#################### INPUT ##################################################
# param_file: Python file of settings (name=value lines). The default,
#     inputs/STEREO_EUVI_overlay_inputs.py,
#     holds every setting and the parameter guide.
#     Copy it for other setups (e.g. one per event); settings a copy
#     leaves out keep the values in inputs/. An unknown name stops the
#     run. Relative paths: current folder first, else this folder.
#     A path on the command line replaces it:
#     python make_STEREO_EUVI_overlay_frames.py my_settings.py
param_file='inputs/STEREO_EUVI_overlay_inputs.py'
#############################################################################

def cor_files(folder,sT,eT):
	"""[(Time, path)] of the full-resolution coronagraph FITS in folder inside [sT,eT], time-sorted."""
	rows=fits_times(folder,sT,eT)
	size=lambda p:max(int(h.header.get('NAXIS1',0)) for h in fits.open(p))
	n=max(size(p) for t,p in rows)
	return [(t,p) for t,p in rows if size(p)==n]

def nearest(times,rows,maxdt):
	"""Path in rows=[(Time,path)] nearest to each time, or None beyond maxdt s."""
	if not rows:return [None]*len(times)
	tr=Time([r[0] for r in rows]);out=[]
	for t in times:
		k=int(np.argmin(np.abs((tr-t).to_value(u.s))))
		out.append(rows[k][1] if abs((tr[k]-t).to_value(u.s))<=maxdt else None)
	return out

if __name__=='__main__':
	_here=Path(__file__).resolve().parent
	if len(sys.argv)>1:param_file=sys.argv[1]  # a path on the command line replaces param_file
	_pf=Path(param_file);_pf=(_pf if _pf.is_absolute() or _pf.exists() else _here/_pf).resolve()
	globals().update(load_params(_here/'inputs'/'STEREO_EUVI_overlay_inputs.py',_pf));print('Settings:',_pf)
	cwd=os.getcwd()
	os.chdir(basedir)
	try:
		warnings.filterwarnings('ignore')
		from Multiwb_datamine import get_STEREO_imgs
		sc=f'{stereo_root}/STEREO_{spacecraft.upper()}'
		if download:get_STEREO_imgs(sT,eT,euvi_dT,spacecraft,['EUVI'],[[euvi_wave]],outdir=stereo_root,helioviewer=False)
		crows=cor_files(f'{sc}/COR2/maps',sT,eT);cfiles=[p for t,p in crows]
		efiles=nearest([t for t,p in crows],fits_times(f'{sc}/EUVI/{euvi_wave}',Time(sT)-euvi_maxdt*u.s,Time(eT)+euvi_maxdt*u.s),euvi_maxdt)
		print(f'{len(cfiles)} COR2 images; {sum(e is not None for e in efiles)} with EUVI {euvi_wave} within {euvi_maxdt} s')
		lc=light_curves(sT,eT,stix_dir,stix_bands,goes_folder,user_datacsv,user_label,user_ylabel,user_style,user_yunit,auto_axis_fix,user_yscale) if lc_panel else None
		base=0 if base_time is None else int(np.argmin([abs((t-Time(base_time)).to_value(u.s)) for t,p in crows]))
		for pa,pb in panels:
			out=f'{outdir}_{pa}'+('' if pa==pb else f'-{pb}')
			paths=make_frames(cfiles,efiles,out,pa,pb,base,npix,diff_clip,disk_rsun,lc,(sT,eT),inner_r,occ_rsun)
			mp4=Path(out)/f'{Path(out).name}.mp4'
			write_mp4(paths,mp4);print(f'{len(paths)} frames, MP4: {mp4}')
	finally:
		os.chdir(cwd)
