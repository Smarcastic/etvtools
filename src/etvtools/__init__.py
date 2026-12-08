"""etvtools: eclipse timing variations of eclipsing binaries from TESS and ground-based surveys.

Main entry points
-----------------
- :func:`etvtools.tess.sector_timings` - per-sector TESS O-C (with primary/secondary split)
- :func:`etvtools.tess.ps_correlation` - starspot test r(P,S)
- :func:`etvtools.survey.binned_shifts` - ASAS-SN / SuperWASP seasonal O-C against a TESS template
- :func:`etvtools.models.fit_all` - linear, quadratic, LTTE and LTTE+quadratic fits with BIC
- :func:`etvtools.models.profile_p3` - profile chi^2 over the outer period
- :func:`etvtools.physics.min_third_mass` - minimum third-body mass
"""
from .models import best_model, fit_all, fit_ltte, fit_polynomial, model_curve, profile_p3
from .oc import OCData, from_sources, load_example, read_oc_csv, write_oc_csv
from .physics import a12_sini, k12, ltte, mass_function, min_third_mass
from .template import fold, make_template, template_flux
from .tess import ps_correlation, sector_timings

__version__ = "0.1.0"

__all__ = ["OCData", "read_oc_csv", "write_oc_csv", "from_sources", "load_example",
           "fold", "make_template", "template_flux", "sector_timings", "ps_correlation",
           "fit_polynomial", "fit_ltte", "fit_all", "best_model", "model_curve", "profile_p3",
           "ltte", "a12_sini", "mass_function", "min_third_mass", "k12", "__version__"]
