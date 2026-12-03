"""Load launcher settings from Python parameter files.

Each launcher reads its settings from two plain Python files of name=value lines:
its template in inputs/ (every setting, its value and the parameter guide) and the
parameter file given as param_file (or on the command line), whose values replace the
template ones. Settings the parameter file leaves out keep the template values. A name
the template does not define (a typo) stops the run.

Importable: load_params(template,param_file=None) -> dict of settings.
"""
import runpy
from pathlib import Path

def _settings(path):
	"""Names defined in the .py file at path (no private names, modules or functions)."""
	return {k:v for k,v in runpy.run_path(str(path)).items() if not k.startswith('_') and not callable(v) and type(v).__name__!='module'}

def load_params(template,param_file=None):
	"""Return the template settings updated by param_file.
	template: path of the template .py; param_file: path of the user .py, or None or the template itself (template only).
	Raises NameError listing any setting in param_file that the template does not define."""
	P=_settings(template)
	if param_file and Path(param_file).resolve()!=Path(template).resolve():
		U=_settings(param_file);bad=sorted(set(U)-set(P))
		if bad:raise NameError(f'Unknown settings in {param_file}: '+', '.join(bad)+f' (see {template})')
		P.update(U)
	return P
