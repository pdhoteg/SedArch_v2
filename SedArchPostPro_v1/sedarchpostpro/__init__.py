"""SedArchPostPro - post-processing tools for SedArch results.

The tools (avgmaps, crop, fitdepth, gpmexport, mcstats, modelexport,
regrid, rockprops, sedfault, structure, wells, wheeler) run as
``python -m sedarchpostpro <tool> [arguments]``; the 3D viewer as
``python -m sedarchpostpro.gui``. Results are .grid (text) or .gridb
(binary) files, parameters TOML files.

  core/    the Result model, result and map files, parameter files
  tools/   the tools and their command line
  export/  ParaView and NetCDF files
  model/   the viewer's model, its readers and exporters
  gui/     the viewer and the post-processing panel

See SedArchPostPro_guide.pdf for a description of every tool.
"""
__version__ = "1.0"
