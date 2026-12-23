"""SedArch paleobathymetry: restore present-day horizons to their paleo water
depth by 3D backstripping, tie them to paleo-water-depth data and write
SedArch_v1 start surfaces. See README.md."""

from .core import (BUILTIN_LITHOLOGIES, ENVIRONMENTS, ConfigError, Result, Setup,
                   compute, fit_compaction, load_setup, read_porosity_data,
                   setup_from_doc, write)

__version__ = "1.0.0"
__all__ = ["BUILTIN_LITHOLOGIES", "ENVIRONMENTS", "ConfigError", "Result", "Setup",
           "compute", "fit_compaction", "load_setup", "read_porosity_data",
           "setup_from_doc", "write"]
