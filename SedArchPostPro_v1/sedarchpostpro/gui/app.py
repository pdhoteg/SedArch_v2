"""
app.py  –  start the SedArchPostPro window.

Usage:
    python -m sedarchpostpro.gui [file] [--workdir dir] [--tool name]

file is opened in the 3D viewer (result, run file, surface or HDF5 file);
--workdir is the folder the tools run in (default: the folder that holds
the sedarchpostpro package); --tool is the tool shown first.
"""

import argparse
import sys
import os

# Windows: Qt6 DLLs installed by other applications can shadow PySide6's own
# Qt DLLs; load PySide6's first
if sys.platform == "win32":
    try:
        import ctypes
        import PySide6 as _p6
        _dir = os.path.dirname(_p6.__file__)
        for _dll in ("Qt6Core.dll", "Qt6Gui.dll", "Qt6Widgets.dll"):
            if os.path.exists(os.path.join(_dir, _dll)):
                ctypes.WinDLL(os.path.join(_dir, _dll))
    except Exception:
        pass


def _use_bundled_qt_plugins():
    """Make PySide6 load the Qt plugins that come with its own wheel.

    Some Python distributions (Anaconda, some Linux packages) put a qt.conf
    next to the Python executable or set QT_PLUGIN_PATH for a different Qt
    (often Qt 5). PySide6 then picks up incompatible platform plugins and
    stops with "Could not find the Qt platform plugin cocoa/windows/xcb".
    Pointing Qt at the wheel's own plugins folder fixes this on macOS,
    Windows and Linux; it does nothing if that folder is not there.
    """
    try:
        import PySide6
    except ImportError:
        sys.exit("SedArchPostPro needs PySide6:  python -m pip install -r requirements.txt")
    pkg = os.path.dirname(PySide6.__file__)
    for sub in ("Qt", "Qt6", ""):
        plugins = os.path.join(pkg, sub, "plugins")
        if os.path.isdir(os.path.join(plugins, "platforms")):
            os.environ["QT_PLUGIN_PATH"] = plugins
            os.environ["QT_QPA_PLATFORM_PLUGIN_PATH"] = os.path.join(plugins, "platforms")
            return plugins
    return None


_QT_PLUGINS = _use_bundled_qt_plugins()

from PySide6.QtCore import Qt, QCoreApplication
from PySide6.QtGui import QSurfaceFormat
from PySide6.QtWidgets import QApplication

from .main_window import MainWindow


def _configure_opengl():
    """Request an OpenGL 3.3 Core Profile context."""
    fmt = QSurfaceFormat()
    fmt.setVersion(3, 3)
    fmt.setProfile(QSurfaceFormat.OpenGLContextProfile.CoreProfile)
    fmt.setDepthBufferSize(24)
    fmt.setSamples(4)          # 4× MSAA anti-aliasing
    fmt.setSwapBehavior(QSurfaceFormat.SwapBehavior.DoubleBuffer)
    QSurfaceFormat.setDefaultFormat(fmt)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m sedarchpostpro.gui",
                                 description="SedArchPostPro window")
    ap.add_argument("file", nargs="?", help="file to open in the 3D viewer")
    ap.add_argument("--workdir", default="", help="folder the tools run in")
    ap.add_argument("--tool", default="", help="tool shown first")
    a = ap.parse_args(sys.argv[1:] if argv is None else argv)
    _configure_opengl()
    if _QT_PLUGINS:
        # Overrides any plugin folder a foreign qt.conf may have set.
        QCoreApplication.setLibraryPaths([_QT_PLUGINS])

    app = QApplication(sys.argv[:1])
    app.setApplicationName("SedArchPostPro")
    app.setOrganizationName("SedArch")

    # Light theme
    app.setStyle("Fusion")
    palette = app.palette()
    from PySide6.QtGui import QColor, QPalette
    white  = QColor(255, 255, 255)
    light  = QColor(240, 242, 245)
    text   = QColor(20,  20,  20)
    palette.setColor(QPalette.ColorRole.Window,          light)
    palette.setColor(QPalette.ColorRole.WindowText,      text)
    palette.setColor(QPalette.ColorRole.Base,            white)
    palette.setColor(QPalette.ColorRole.AlternateBase,   QColor(230, 232, 235))
    palette.setColor(QPalette.ColorRole.ToolTipBase,     white)
    palette.setColor(QPalette.ColorRole.ToolTipText,     text)
    palette.setColor(QPalette.ColorRole.Text,            text)
    palette.setColor(QPalette.ColorRole.Button,          light)
    palette.setColor(QPalette.ColorRole.ButtonText,      text)
    palette.setColor(QPalette.ColorRole.Highlight,       QColor(42, 130, 218))
    palette.setColor(QPalette.ColorRole.HighlightedText, white)
    palette.setColor(QPalette.ColorRole.Mid,             QColor(200, 202, 206))
    palette.setColor(QPalette.ColorRole.Shadow,          QColor(140, 140, 140))
    app.setPalette(palette)

    win = MainWindow(a.file, workdir=a.workdir, tool=a.tool)
    win.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
