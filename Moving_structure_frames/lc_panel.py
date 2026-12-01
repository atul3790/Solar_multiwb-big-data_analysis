"""
lc_panel.py -- the light-curve panel shared by all Moving_structure_frames makers.

Layout: GOES XRS-B (1-8 A) always on the left log axis. On the right, optional:
  - STIX quick-look bands (counts/s), and/or
  - a user light curve from a CSV (e.g. Fermi-LAT, radio), labelled by the user.
Each gets its own right log axis; when both are given the second is offset outward.
Neither given: GOES only, no right axis.

User CSV columns: datetime (UTC), flux (>0); optional flux_error or
flux_error_lower/flux_error_upper, is_upper_limit, time_error_seconds [s].
user_style 'points' draws error bars (upper limits as arrows); 'line' suits dense
series such as radio.

Dependencies: numpy, pandas, matplotlib, astropy; Multiwb_datamine (Solar_data_mining)
for STIX downloads.
Importable: get_stix, read_user_csv, draw_lc, save_lightcurve_frames.
"""
import warnings
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib.pyplot as plt,matplotlib.dates as mdates
from astropy.time import Time

STIX_COLORS=['#2a78d6','#1baf7a','#6250d6','#e87ba4','#008300']
USER_COLOR='#9c260b'
LAT_LABEL='LAT >100 MeV'
LAT_YLABEL='LAT flux\n(ph cm$^{-2}$ s$^{-1}$)'

def get_stix(sT,eT,stix_dir,stix_bands):
	"""1-min means of the STIX quick-look stix_bands (str or list, e.g. '4-10 keV') for sT-eT,
	Earth light-arrival UT, DataFrame indexed by UTC time. Reads the cached
	STIX_QL_<sT>-<eT>.csv in stix_dir, else downloads it with Multiwb_datamine.get_STIX_LC.
	Returns None when stix_bands is empty/None, or (with a warning) when SOAR has no
	STIX data, e.g. before 2020."""
	if not stix_bands:return None
	bands=[stix_bands] if isinstance(stix_bands,str) else list(stix_bands)
	tag=lambda t:Time(t).strftime('%Y%m%dT%H%M%S')
	csv=Path(stix_dir)/f'STIX_QL_{tag(sT)}-{tag(eT)}.csv'
	try:
		if csv.is_file():stix=pd.read_csv(csv)
		else:
			from Multiwb_datamine import get_STIX_LC
			stix=get_STIX_LC(sT,eT,outdir=str(stix_dir))[0]
	except FileNotFoundError as exc:
		warnings.warn(f'{exc} Light-curve panel drawn without STIX.');return None
	stix['datetime']=pd.to_datetime(stix['datetime'],utc=True,format='mixed')
	bad=[b for b in bands if b not in stix]
	if bad:raise ValueError(f'Unknown STIX band(s) {bad}; use {[k for k in stix if "keV" in k]}.')
	return stix.set_index('datetime')[bands].resample('1min').mean()

def read_user_csv(csv,sT,eT,label=LAT_LABEL,ylabel=LAT_YLABEL,style='points'):
	"""Rows of the user light-curve CSV inside sT-eT (columns in the module docstring),
	with label, ylabel and style kept in .attrs for draw_lc. Returns None when csv is
	None/'' or (with a warning) when the file has no rows inside sT-eT."""
	if csv in (None,''):return None
	if style not in ('points','line'):raise ValueError("user_style must be 'points' or 'line'.")
	d=pd.read_csv(csv);d['datetime']=pd.to_datetime(d['datetime'],utc=True,format='mixed')
	d=d.loc[d['datetime'].between(pd.Timestamp(sT,tz='UTC'),pd.Timestamp(eT,tz='UTC'))].sort_values('datetime')
	if d.empty:
		warnings.warn(f'No {label} data in {csv} inside sT-eT; light-curve panel drawn without it.');return None
	if not np.all(np.isfinite(d['flux'])&(d['flux']>0)):raise ValueError(f'{csv}: flux must be finite and positive (log axis).')
	for c in ('flux_error_lower','flux_error_upper'):
		if c not in d:d[c]=d['flux_error'] if 'flux_error' in d else 0.
	if 'time_error_seconds' not in d:d['time_error_seconds']=0.
	d['is_upper_limit']=d['is_upper_limit'].astype(str).str.lower().isin(['true','1']) if 'is_upper_limit' in d else False
	d.attrs.update(label=label,ylabel=ylabel,style=style)
	return d

def _nice_limits(d):
	"""Log y-limits from flux -+ errors, rounded out to 1 or 5 x 10^n; None if undefined."""
	lo=(d['flux']-d['flux_error_lower']).where(lambda x:x>0,d['flux']).min();hi=(d['flux']+d['flux_error_upper']).max()
	if not (np.isfinite(lo) and np.isfinite(hi) and 0<lo<=hi):return None
	e10=lambda x:10**np.floor(np.log10(x));m=hi/e10(hi)
	return (5 if lo/e10(lo)>=5 else 1)*e10(lo),(1 if m<=1 else 5 if m<=5 else 10)*e10(hi)

def draw_lc(ax,goes,stix=None,user=None,window=None,t_line=None,label_size=17,tick_size=14,
	legend='above',legend_size=12,goes_ylim=None,offset=None):
	"""Draw the light-curve panel on ax and return its axes [GOES, right axes...].
	goes: XRS-B 'flux' [W m-2] DataFrame indexed by UTC time (or with a 'datetime' column).
	stix: get_stix output or None. user: read_user_csv output or None.
	window: (sT,eT) x-range. t_line: datetime of the dotted frame marker.
	legend: 'above' (one row over the panel), 'inside' (upper right) or None.
	goes_ylim: fixed GOES limits, e.g. (1e-7,1e-3); None autoscales.
	offset: points between the first and second right axes; None: 6 x label_size (clears the first axis labels)."""
	g=goes.set_index('datetime') if 'datetime' in goes else goes
	g=g.copy();g.index=pd.to_datetime(g.index,utc=True)
	ax.plot(g.index,g['flux'].where(g['flux']>0),color='orange',lw=1.4,label='GOES 1–8 Å')
	ax.set_yscale('log');ax.set_ylabel('GOES flux\n(W m$^{-2}$)',fontsize=label_size)
	if goes_ylim:ax.set_ylim(*goes_ylim)
	axes=[ax]
	def right(color):
		r=ax.twinx();r.set_yscale('log')
		if len(axes)>1:r.spines['right'].set_position(('outward',offset or 6*label_size))
		if color:r.tick_params(axis='y',which='both',colors=color);r.spines['right'].set_color(color)
		axes.append(r);return r
	if stix is not None:
		col=STIX_COLORS[0] if stix.shape[1]==1 else None
		sx=right(col)
		for b,c in zip(stix.columns,STIX_COLORS):sx.plot(stix.index,stix[b].where(stix[b]>0),color=c,lw=1.2,label=f'STIX {b}')
		sx.set_ylabel('STIX\n(counts s$^{-1}$)',fontsize=label_size,**({'color':col} if col else {}))
	if user is not None:
		a=user.attrs;ux=right(USER_COLOR)
		if a.get('style')=='line':ux.plot(user['datetime'],user['flux'],color=USER_COLOR,lw=1.2,label=a['label'])
		else:
			for ul,(fmt,lab) in ((False,('o',a['label'])),(True,('v',a['label']+' upper limit'))):
				d=user.loc[user['is_upper_limit']==ul]
				if d.empty:continue
				ux.errorbar(mdates.date2num(d['datetime'].tolist()),d['flux'],
					yerr=.3*d['flux'] if ul else d[['flux_error_lower','flux_error_upper']].to_numpy().T,
					xerr=d['time_error_seconds'].to_numpy()/86400,uplims=ul,fmt=fmt,color=USER_COLOR,ms=5,capsize=3,lw=1,label=lab)
			if (lim:=_nice_limits(user.loc[~user['is_upper_limit']] if (~user['is_upper_limit']).any() else user)):ux.set_ylim(*lim)
		ux.set_ylabel(a['ylabel'],fontsize=label_size,color=USER_COLOR)
	if t_line is not None:ax.axvline(t_line,color='k',ls=':',lw=1.4)
	if window is not None:ax.set_xlim(pd.Timestamp(window[0]),pd.Timestamp(window[1]))
	ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4,maxticks=9))
	ax.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'));ax.grid(alpha=.2)
	for x in axes:x.tick_params(which='both',labelsize=tick_size)  # 'both': log axes spanning < 1 decade label minor ticks
	if legend:
		h,l=[],[]
		for x in axes:hh,ll=x.get_legend_handles_labels();h+=hh;l+=ll
		if legend=='above':ax.legend(h,l,loc='lower center',bbox_to_anchor=(.5,1.),ncol=len(l),fontsize=legend_size,frameon=False)
		else:ax.legend(h,l,loc='upper right',fontsize=legend_size)
	return axes

def save_lightcurve_frames(frames,goes,flux_csv,sT,eT,outdir,figsize=(10,12),dpi=90,
	flux_label=LAT_LABEL,flux_ylabel=LAT_YLABEL,user_style='points',stix=None):
	"""Put the light-curve panel under each overlay PNG (named overlay_YYYYmmdd_HHMMSS.png)
	and save it under the same name in outdir; returns the written paths.
	goes: XRS-B DataFrame (may be empty); flux_csv: user CSV or None, drawn with
	flux_label, flux_ylabel and user_style; stix: get_stix output or None."""
	user=read_user_csv(flux_csv,sT,eT,flux_label,flux_ylabel,user_style)
	if goes.empty and user is None and stix is None:raise ValueError('No GOES, STIX or user data in the event interval')
	start,end=pd.Timestamp(sT),pd.Timestamp(eT)
	date=start.strftime('%Y-%m-%d')+(' — '+end.strftime('%Y-%m-%d') if start.date()!=end.date() else '')
	folder=Path(outdir);folder.mkdir(parents=True,exist_ok=True);written=[]
	for frame in frames:
		stamp=pd.to_datetime(Path(frame).stem.removeprefix('overlay_'),format='%Y%m%d_%H%M%S',utc=True)
		fig=plt.figure(figsize=figsize,dpi=dpi)
		try:
			grid=fig.add_gridspec(2,1,height_ratios=[3,1.35],hspace=.06)
			im=fig.add_subplot(grid[0]);im.imshow(plt.imread(frame));im.axis('off')
			ax=fig.add_subplot(grid[1])
			axes=draw_lc(ax,goes,stix,user,(sT,eT),stamp,legend='inside',legend_size=11,goes_ylim=(1e-7,1e-3))
			ax.text(.02,.97,stamp.strftime('%Y-%m-%d %H:%M:%S UT'),transform=ax.transAxes,ha='left',va='top',fontsize=12)
			ax.set_xlabel('Time (UT) '+date,fontsize=17)
			fig.subplots_adjust(left=.13,right=.86 if len(axes)<3 else .74,bottom=.08,top=.99)
			path=folder/f'overlay_{stamp:%Y%m%d_%H%M%S}.png'
			fig.savefig(path,dpi=dpi);written.append(str(path))
		finally:plt.close(fig)
	return written
