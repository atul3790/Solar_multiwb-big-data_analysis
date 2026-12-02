"""
lc_panel.py -- the light-curve panel shared by all Dynamic_structure_tracking makers.

Layout: GOES XRS-B (1-8 A) always on the left axis. On the right, optional:
  - STIX quick-look bands (counts/s), and/or
  - a user light curve from a CSV (e.g. Fermi-LAT, radio), labelled by the user.
Each gets its own right axis; when both are given the second is offset outward.
Neither given: GOES only, no right axis.

Axis rule (GOES, STIX, and the user axis when auto_axis_fix=True), from the data in sT-eT:
  - ymax/ymin <= 1000: data divided by 10^p, p = floor(log10(sqrt(ymin*ymax))), on a log
    axis with plain-number ticks (about 0.1-100); label 'name\n(x10^p unit)' ('x10' for
    p=1, no factor for p=0).
  - wider range: log10 of the data on a linear axis, label 'log(name)\n(unit)'.
auto_axis_fix=False: user_yscale 'linear' or 'log', data unscaled, label 'name\n(unit)'.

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
from matplotlib.ticker import LogLocator,FuncFormatter,NullFormatter
from astropy.time import Time

STIX_COLORS=['#2a78d6','#1baf7a','#6250d6','#e87ba4','#008300']
USER_COLOR='#9c260b'
LAT_LABEL='LAT >100 MeV'
LAT_YLABEL='LAT flux'
LAT_YUNIT='ph cm$^{-2}$ s$^{-1}$'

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

def read_user_csv(csv,sT,eT,label=LAT_LABEL,ylabel=LAT_YLABEL,style='points',yunit=LAT_YUNIT,auto=True,yscale='log'):
	"""Rows of the user light-curve CSV inside sT-eT (columns in the module docstring), with
	label (legend), ylabel (axis name), yunit, style ('points'/'line'), auto (auto_axis_fix)
	and yscale ('linear'/'log', used when auto is False) kept in .attrs for draw_lc.
	Returns None when csv is None/'' or (with a warning) when the file has no rows in sT-eT."""
	if csv in (None,''):return None
	if style not in ('points','line'):raise ValueError("user_style must be 'points' or 'line'.")
	if yscale not in ('linear','log'):raise ValueError("user_yscale must be 'linear' or 'log'.")
	d=pd.read_csv(csv);d['datetime']=pd.to_datetime(d['datetime'],utc=True,format='mixed')
	d=d.loc[d['datetime'].between(pd.to_datetime(sT,utc=True),pd.to_datetime(eT,utc=True))].sort_values('datetime')
	if d.empty:
		warnings.warn(f'No {label} data in {csv} inside sT-eT; light-curve panel drawn without it.');return None
	if not np.all(np.isfinite(d['flux'])&(d['flux']>0)):raise ValueError(f'{csv}: flux must be finite and positive (log axis).')
	for c in ('flux_error_lower','flux_error_upper'):
		if c not in d:d[c]=d['flux_error'] if 'flux_error' in d else 0.
	if 'time_error_seconds' not in d:d['time_error_seconds']=0.
	d['is_upper_limit']=d['is_upper_limit'].astype(str).str.lower().isin(['true','1']) if 'is_upper_limit' in d else False
	d.attrs.update(label=label,ylabel=ylabel,style=style,yunit=yunit or '',auto=bool(auto),yscale=yscale)
	return d

def _nice_limits(d):
	"""Log y-limits from flux -+ errors, rounded out to 1 or 5 x 10^n; None if undefined."""
	lo=(d['flux']-d['flux_error_lower']).where(lambda x:x>0,d['flux']).min();hi=(d['flux']+d['flux_error_upper']).max()
	if not (np.isfinite(lo) and np.isfinite(hi) and 0<lo<=hi):return None
	e10=lambda x:10**np.floor(np.log10(x));m=hi/e10(hi)
	return (5 if lo/e10(lo)>=5 else 1)*e10(lo),(1 if m<=1 else 5 if m<=5 else 10)*e10(hi)

def axis_mode(values):
	"""('scaled', p) when the positive finite values span <= 1000x, p = floor(log10(sqrt(min*max)));
	else ('log10', 0). ('scaled', 0) if there are no usable values."""
	v=np.asarray(values,float);v=v[np.isfinite(v)&(v>0)]
	if not v.size:return 'scaled',0
	lo,hi=v.min(),v.max()
	return ('scaled',int(np.floor(np.log10(np.sqrt(lo*hi))))) if hi/lo<=1000 else ('log10',0)

def axis_label(name,unit,mode,p=0):
	"""Axis label for axis_mode: 'name\n(x10^p unit)', 'log(name)\n(unit)' or 'name\n(unit)'."""
	if mode=='log10':name=f'log({name})'
	f='' if mode!='scaled' or p==0 else r'$\times$10' if p==1 else rf'$\times$10$^{{{p}}}$'
	u=' '.join(s for s in (f,unit) if s)
	return name+(f'\n({u})' if u else '')

def _apply(y,mode,p):
	"""Plotted values: y/10^p ('scaled'), log10(y) ('log10', NaN where y<=0) or y."""
	y=np.asarray(y,float)
	if mode=='scaled':return y/10.**p
	if mode=='log10':return np.log10(np.where(y>0,y,np.nan))
	return y

def _set_axis(ax,mode,yscale='log',span=None):
	"""Scale and ticks: 'scaled' log axis with plain-number ticks (1,2,3,5 / 1,2,5 / 1 per decade
	for spans <10 / <100 / larger); 'log10' linear; otherwise yscale with default ticks."""
	if mode=='log10':ax.set_yscale('linear');return
	if mode!='scaled':ax.set_yscale(yscale);return
	ax.set_yscale('log');subs=(1,2,3,5) if span and span<10 else (1,2,5) if span and span<100 else (1.,)
	ax.yaxis.set_major_locator(LogLocator(10,subs=subs));ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:g}'))
	ax.yaxis.set_minor_locator(LogLocator(10,subs='auto'));ax.yaxis.set_minor_formatter(NullFormatter())

def _span(v):
	v=np.asarray(v,float);v=v[np.isfinite(v)&(v>0)];return v.max()/v.min() if v.size else None

def draw_lc(ax,goes,stix=None,user=None,window=None,t_line=None,label_size=17,tick_size=14,
	legend='above',legend_size=12,offset=None):
	"""Draw the light-curve panel on ax and return its axes [GOES, right axes...].
	goes: XRS-B 'flux' [W m-2] DataFrame indexed by UTC time (or with a 'datetime' column).
	stix: get_stix output or None. user: read_user_csv output or None.
	window: (sT,eT) x-range; also the interval whose data set each axis (module docstring).
	t_line: datetime of the dotted frame marker.
	legend: 'above' (one row over the panel), 'inside' (upper right) or None.
	offset: points between the first and second right axes; None: 6 x label_size (clears the first axis labels)."""
	cut=(lambda s:s.loc[pd.to_datetime(window[0],utc=True):pd.to_datetime(window[1],utc=True)]) if window is not None else (lambda s:s)
	g=goes.set_index('datetime') if 'datetime' in goes else goes
	g=g.copy();g.index=pd.to_datetime(g.index,utc=True);g=g.sort_index()
	gv=cut(g['flux']).where(lambda s:s>0);mode,p=axis_mode(gv)
	ax.plot(g.index,_apply(g['flux'].where(g['flux']>0),mode,p),color='orange',lw=1.4,label='GOES 1–8 Å')
	_set_axis(ax,mode,span=_span(gv));ax.set_ylabel(axis_label('GOES flux','W m$^{-2}$',mode,p),fontsize=label_size)
	axes=[ax]
	def right(color):
		r=ax.twinx()
		if len(axes)>1:r.spines['right'].set_position(('outward',offset or 6*label_size))
		if color:r.tick_params(axis='y',which='both',colors=color);r.spines['right'].set_color(color)
		axes.append(r);return r
	if stix is not None:
		col=STIX_COLORS[0] if stix.shape[1]==1 else None
		sx=right(col);sv=cut(stix).to_numpy().ravel();mode,p=axis_mode(sv)
		for b,c in zip(stix.columns,STIX_COLORS):sx.plot(stix.index,_apply(stix[b].where(stix[b]>0),mode,p),color=c,lw=1.2,label=f'STIX {b}')
		_set_axis(sx,mode,span=_span(sv))
		sx.set_ylabel(axis_label('STIX flux','counts s$^{-1}$',mode,p),fontsize=label_size,**({'color':col} if col else {}))
		if col:sx.tick_params(axis='y',which='both',colors=col)
	if user is not None:
		a=user.attrs;ux=right(USER_COLOR);f=user['flux'].to_numpy(float)
		lo=np.where(f-user['flux_error_lower']>0,f-user['flux_error_lower'],np.nan);hi=f+user['flux_error_upper'].to_numpy(float)
		if a.get('style')=='line':lo=hi=f
		ul=user['is_upper_limit'].to_numpy(bool);lo=np.where(ul,.7*f,lo);hi=np.where(ul,f,hi)
		mode,p=axis_mode(np.r_[f,lo,hi]) if a.get('auto',True) else ('fixed',0)
		T=lambda y:_apply(y,mode,p)
		if a.get('style')=='line':ux.plot(user['datetime'],T(f),color=USER_COLOR,lw=1.2,label=a['label'])
		else:
			for u_,(fmt,lab) in ((False,('o',a['label'])),(True,('v',a['label']+' upper limit'))):
				k=ul==u_
				if not k.any():continue
				y=T(f[k]);err=np.nan_to_num(np.vstack([y-T(lo[k]),T(hi[k])-y]))
				ux.errorbar(mdates.date2num(user['datetime'][k].tolist()),y,yerr=err,
					xerr=user['time_error_seconds'].to_numpy(float)[k]/86400,uplims=u_,fmt=fmt,color=USER_COLOR,ms=5,capsize=3,lw=1,label=lab)
		_set_axis(ux,mode,a.get('yscale','log'),span=_span(np.r_[f,lo,hi]))
		if a.get('style')!='line' and not (mode=='fixed' and a.get('yscale')=='linear') and (lim:=_nice_limits(user.loc[~user['is_upper_limit']] if (~user['is_upper_limit']).any() else user)):
			ux.set_ylim(*T(np.array(lim)))  # points: limits rounded out to 1 or 5 x 10^n (in plotted units)
		ux.set_ylabel(axis_label(a['ylabel'],a.get('yunit',''),mode,p),fontsize=label_size,color=USER_COLOR)
	if t_line is not None:ax.axvline(t_line,color='k',ls=':',lw=1.4)
	if window is not None:ax.set_xlim(pd.Timestamp(window[0]),pd.Timestamp(window[1]))
	ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4,maxticks=9))
	ax.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'));ax.grid(alpha=.2)
	for x in axes:x.tick_params(which='both',labelsize=tick_size)
	if legend:
		h,l=[],[]
		for x in axes:hh,ll=x.get_legend_handles_labels();h+=hh;l+=ll
		if legend=='above':ax.legend(h,l,loc='lower center',bbox_to_anchor=(.5,1.),ncol=len(l),fontsize=legend_size,frameon=False)
		else:ax.legend(h,l,loc='upper right',fontsize=legend_size)
	return axes

def save_lightcurve_frames(frames,goes,flux_csv,sT,eT,outdir,figsize=(10,12),dpi=90,
	flux_label=LAT_LABEL,flux_ylabel=LAT_YLABEL,user_style='points',stix=None,
	user_yunit=LAT_YUNIT,auto_axis_fix=True,user_yscale='log'):
	"""Put the light-curve panel under each overlay PNG (named overlay_YYYYmmdd_HHMMSS.png)
	and save it under the same name in outdir; returns the written paths.
	goes: XRS-B DataFrame (may be empty); flux_csv: user CSV or None, drawn with flux_label
	(legend), flux_ylabel + user_yunit (axis), user_style, auto_axis_fix and user_yscale
	(read_user_csv); stix: get_stix output or None."""
	user=read_user_csv(flux_csv,sT,eT,flux_label,flux_ylabel,user_style,user_yunit,auto_axis_fix,user_yscale)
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
			axes=draw_lc(ax,goes,stix,user,(sT,eT),stamp,legend='inside',legend_size=11)
			ax.text(.02,.97,stamp.strftime('%Y-%m-%d %H:%M:%S UT'),transform=ax.transAxes,ha='left',va='top',fontsize=12)
			ax.set_xlabel('Time (UT) '+date,fontsize=17)
			fig.subplots_adjust(left=.13,right=.86 if len(axes)<3 else .74,bottom=.08,top=.99)
			path=folder/f'overlay_{stamp:%Y%m%d_%H%M%S}.png'
			fig.savefig(path,dpi=dpi);written.append(str(path))
		finally:plt.close(fig)
	return written
