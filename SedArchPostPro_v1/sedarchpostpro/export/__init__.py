"""Writing a result for other programs: ParaView (.pvd, .vts), NetCDF (.nc).

    export_result(result, 'model.pvd', every=5)
"""
from __future__ import annotations

import os

from ..core.result import ToolError
from .netcdf import write_netcdf_result
from .vtk import write_pvd, write_vts_result

SUFFIXES = ('.pvd', '.vts', '.nc')


def is_export_path(path) -> bool:
    return os.path.splitext(str(path))[1].lower() in SUFFIXES


def export_result(r, path, every=1):
    ext = os.path.splitext(str(path))[1].lower()
    if ext == '.pvd':
        write_pvd(r, path, every)
    elif ext == '.vts':
        write_vts_result(r, path)
    elif ext == '.nc':
        write_netcdf_result(r, path)
    else:
        raise ToolError(f"'{path}': export files end in .pvd, .vts or .nc")
