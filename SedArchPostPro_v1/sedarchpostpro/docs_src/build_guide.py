"""
build_guide.py - builds the SedArchPostPro user guide (PDF).

Usage:  python3 build_guide.py [figures_dir] [output.pdf]
Defaults: figures in ./figures (made by make_figures.py), PDF written next to the package
as SedArchPostPro_guide.pdf. Needs reportlab and Pillow, and the macOS fonts
Avenir Next, Georgia and Menlo.
"""
import os
import re
import sys

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT, TA_RIGHT
from reportlab.lib.fonts import addMapping
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (BaseDocTemplate, CondPageBreak, Flowable, Frame, Image, KeepTogether,
                                NextPageTemplate, PageBreak, PageTemplate, Paragraph, Spacer, Table,
                                TableStyle)
from reportlab.platypus.tableofcontents import TableOfContents

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "figures")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "..", "SedArchPostPro_guide.pdf")

# ---------------------------------------------------------------- fonts
SYS = "/System/Library/Fonts/"
SUP = SYS + "Supplemental/"
for name, path, idx in [("Sans", SYS + "Avenir Next.ttc", 7), ("Sans-Medium", SYS + "Avenir Next.ttc", 5),
                        ("Sans-Demi", SYS + "Avenir Next.ttc", 2), ("Sans-Italic", SYS + "Avenir Next.ttc", 4),
                        ("Sans-Bold", SYS + "Avenir Next.ttc", 0), ("Mono", SYS + "Menlo.ttc", 0),
                        ("Mono-Bold", SYS + "Menlo.ttc", 1)]:
    pdfmetrics.registerFont(TTFont(name, path, subfontIndex=idx))
for name, f in [("Serif", "Georgia.ttf"), ("Serif-Bold", "Georgia Bold.ttf"),
                ("Serif-Italic", "Georgia Italic.ttf"), ("Serif-BoldItalic", "Georgia Bold Italic.ttf")]:
    pdfmetrics.registerFont(TTFont(name, SUP + f))
addMapping("Serif", 0, 0, "Serif"); addMapping("Serif", 1, 0, "Serif-Bold")
addMapping("Serif", 0, 1, "Serif-Italic"); addMapping("Serif", 1, 1, "Serif-BoldItalic")
addMapping("Sans", 0, 0, "Sans"); addMapping("Sans", 1, 0, "Sans-Demi")
addMapping("Sans", 0, 1, "Sans-Italic"); addMapping("Sans", 1, 1, "Sans-Demi")
addMapping("Mono", 0, 0, "Mono"); addMapping("Mono", 1, 0, "Mono-Bold")
addMapping("Mono", 0, 1, "Mono"); addMapping("Mono", 1, 1, "Mono-Bold")

# ---------------------------------------------------------------- palette and styles
ACCENT = colors.HexColor("#1f5f73")
ACCENT_LIGHT = colors.HexColor("#e8f1f3")
INK = colors.HexColor("#2b3238")
MUTED = colors.HexColor("#6b7780")
RULE = colors.HexColor("#d5dadd")
CODE_BG = colors.HexColor("#f5f6f7")
NOTE_BG = colors.HexColor("#fbf6e6")
NOTE_BAR = colors.HexColor("#c9a54a")

body = ParagraphStyle("body", fontName="Serif", fontSize=9.8, leading=14.6, textColor=INK, spaceAfter=7)
lead = ParagraphStyle("lead", parent=body, fontSize=11, leading=16.5, textColor=INK, spaceAfter=10)
small = ParagraphStyle("small", parent=body, fontSize=8.2, leading=11.5, textColor=MUTED)
h1 = ParagraphStyle("h1", fontName="Sans-Demi", fontSize=24, leading=29, textColor=INK, spaceAfter=14)
h1num = ParagraphStyle("h1num", fontName="Sans-Demi", fontSize=11, leading=14, textColor=ACCENT, spaceAfter=2)
h2 = ParagraphStyle("h2", fontName="Sans-Demi", fontSize=13, leading=17, textColor=ACCENT, spaceBefore=14,
                    spaceAfter=5, keepWithNext=1)
h3 = ParagraphStyle("h3", fontName="Sans-Demi", fontSize=10.2, leading=13.5, textColor=INK, spaceBefore=9,
                    spaceAfter=3, keepWithNext=1)
bul = ParagraphStyle("bul", parent=body, leftIndent=15, bulletIndent=3, spaceAfter=3.5)
code = ParagraphStyle("code", fontName="Mono", fontSize=8.1, leading=11.4, textColor=INK)
eq = ParagraphStyle("eq", fontName="Serif-Italic", fontSize=10, leading=15, alignment=TA_CENTER,
                    spaceBefore=1, spaceAfter=7, textColor=INK)
cap = ParagraphStyle("cap", fontName="Sans", fontSize=8.2, leading=11.4, textColor=MUTED, spaceAfter=12)
cell = ParagraphStyle("cell", fontName="Serif", fontSize=8.7, leading=11.8, textColor=INK)
cellh = ParagraphStyle("cellh", fontName="Sans-Demi", fontSize=8.2, leading=11, textColor=ACCENT)
cellm = ParagraphStyle("cellm", fontName="Mono", fontSize=7.9, leading=11.2, textColor=INK)
notelab = ParagraphStyle("notelab", fontName="Sans-Demi", fontSize=8.2, leading=11, textColor=colors.HexColor("#8a6a12"))
notetxt = ParagraphStyle("notetxt", parent=body, fontSize=9.0, leading=13, spaceAfter=0)
glance_k = ParagraphStyle("gk", fontName="Sans-Demi", fontSize=8.2, leading=11.5, textColor=ACCENT)
glance_v = ParagraphStyle("gv", fontName="Serif", fontSize=8.9, leading=12.2, textColor=INK)
toc1 = ParagraphStyle("toc1", fontName="Sans-Medium", fontSize=10.5, leading=15, leftIndent=0, textColor=INK,
                      spaceBefore=5)
toc2 = ParagraphStyle("toc2", fontName="Sans", fontSize=9, leading=12.5, leftIndent=18, textColor=MUTED)

S = []
FIGNO = [0]
CHAPTER = [0]


def M(t):
    """Inline monospace."""
    return "<font name='Mono' size='8.4'>%s</font>" % t


class Anchor(Flowable):
    """Zero-size marker that reports a heading to the table of contents and running header."""

    def __init__(self, level, text, key):
        super().__init__()
        self.level, self.text, self.key = level, text, key
        self.width = self.height = 0

    def draw(self):
        self.canv.bookmarkPage(self.key)
        self.canv.addOutlineEntry(self.text, self.key, level=self.level)


class Title(Flowable):
    """Zero-size marker that sets the running header without a contents entry."""

    def __init__(self, text):
        super().__init__()
        self.text = text
        self.width = self.height = 0

    def draw(self):
        pass


class Doc(BaseDocTemplate):
    chapter_title = ""

    def beforeDocument(self):
        Doc.chapter_title = ""

    def afterFlowable(self, f):
        if isinstance(f, Title):
            Doc.chapter_title = f.text
        if isinstance(f, Anchor):
            if f.level == 0:
                Doc.chapter_title = f.text
            self.notify("TOCEntry", (f.level, f.text, self.page, f.key))


TOOL_RE = re.compile(r"(?<![\w/.\-])(fitdepth|rockprops|crop|avgmaps|regrid|gpmexport|mcstats)(?![\w\-])(?!\.\w)")


def T(t):
    """Set tool names in prose in the tool style; {wells} marks the wells tool."""
    parts = re.split(r"(<font name='Mono'.*?</font>)", t)
    for i in range(0, len(parts), 2):
        p = TOOL_RE.sub(lambda m: TOOLFMT % m.group(1), parts[i])
        parts[i] = p.replace("{wells}", TOOLFMT % "wells")
    return "".join(parts)


TOOLFMT = "<font name='Sans-Demi' color='#1f5f73'>%s</font>"


def P(t, st=body):
    if st not in (h1, h1num, h2, h3, code):
        t = T(t)
    S.append(Paragraph(t, st))


def CHAP(title, appendix=None):
    S.append(NextPageTemplate("body"))
    S.append(PageBreak())
    if appendix is not None:
        label = ("APPENDIX %s" % appendix).strip()
        full = ("Appendix %s" % appendix).strip() + "  " + title
    else:
        CHAPTER[0] += 1
        label, full = "CHAPTER %d" % CHAPTER[0], "%d  %s" % (CHAPTER[0], title)
    S.append(Anchor(0, full, "c%s" % (CHAPTER[0] if appendix is None else "app" + appendix)))
    S.append(Spacer(1, 6))
    P(label, h1num)
    P(title, h1)
    S.append(Rule(ACCENT, 1.4, 0.55 * inch, after=14))


def H2(t):
    key = "s%d" % len(S)
    S.append(CondPageBreak(1.3 * inch))
    S.append(Anchor(1, t, key))
    P(t, h2)


def H3(t):
    P(t, h3)


def B(items):
    for t in items:
        S.append(Paragraph(T(t), bul, bulletText="•"))


def NUM(items):
    for i, t in enumerate(items, 1):
        S.append(Paragraph(T(t), bul, bulletText="%d." % i))


def EQ(t):
    P(t, eq)


class Rule(Flowable):
    def __init__(self, color=RULE, width=0.5, length=None, after=6):
        super().__init__()
        self.color, self.lw, self.length, self.after = color, width, length, after

    def wrap(self, aw, ah):
        self.aw = aw
        return aw, self.lw + self.after

    def draw(self):
        self.canv.setStrokeColor(self.color)
        self.canv.setLineWidth(self.lw)
        self.canv.line(0, self.after, self.length or self.aw, self.after)


def CODE(text):
    lines = text.strip("\n").split("\n")
    para = Paragraph("<br/>".join(l.replace("&", "&amp;").replace("<", "&lt;").replace(" ", "&nbsp;") for l in lines), code)
    t = Table([[para]], colWidths=["100%"])
    t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), CODE_BG),
                           ("LINEBEFORE", (0, 0), (0, -1), 2, ACCENT),
                           ("LEFTPADDING", (0, 0), (-1, -1), 10), ("RIGHTPADDING", (0, 0), (-1, -1), 8),
                           ("TOPPADDING", (0, 0), (-1, -1), 6), ("BOTTOMPADDING", (0, 0), (-1, -1), 7)]))
    S.append(t)
    S.append(Spacer(1, 9))


def NOTE(text, label="Note"):
    t = Table([[Paragraph(label.upper(), notelab)], [Paragraph(T(text), notetxt)]], colWidths=["100%"])
    t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), NOTE_BG),
                           ("LINEBEFORE", (0, 0), (0, -1), 2, NOTE_BAR),
                           ("LEFTPADDING", (0, 0), (-1, -1), 10), ("RIGHTPADDING", (0, 0), (-1, -1), 10),
                           ("TOPPADDING", (0, 0), (0, 0), 7), ("BOTTOMPADDING", (0, 0), (0, 0), 1),
                           ("TOPPADDING", (0, 1), (0, 1), 1), ("BOTTOMPADDING", (0, 1), (0, 1), 8)]))
    S.append(KeepTogether([t, Spacer(1, 9)]))


def GLANCE(rows):
    data = [[Paragraph(k.upper(), glance_k), Paragraph(T(v), glance_v)] for k, v in rows]
    t = Table(data, colWidths=[0.95 * inch, None])
    t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), ACCENT_LIGHT),
                           ("VALIGN", (0, 0), (-1, -1), "TOP"),
                           ("LEFTPADDING", (0, 0), (-1, -1), 10), ("RIGHTPADDING", (0, 0), (-1, -1), 10),
                           ("TOPPADDING", (0, 0), (-1, -1), 4), ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
                           ("TOPPADDING", (0, 0), (-1, 0), 9), ("BOTTOMPADDING", (0, -1), (-1, -1), 9)]))
    S.append(t)
    S.append(Spacer(1, 12))


def TABLE(rows, widths, mono=(0,)):
    data = []
    for r, row in enumerate(rows):
        out = []
        for c, v in enumerate(row):
            st = cellh if r == 0 else (cellm if c in mono else cell)
            out.append(Paragraph(v if st is not cell else T(v), st))
        data.append(out)
    t = Table(data, colWidths=[w * inch for w in widths], repeatRows=1, hAlign="LEFT")
    t.setStyle(TableStyle([("LINEBELOW", (0, 0), (-1, 0), 0.9, ACCENT),
                           ("LINEBELOW", (0, 1), (-1, -1), 0.35, RULE),
                           ("VALIGN", (0, 0), (-1, -1), "TOP"),
                           ("LEFTPADDING", (0, 0), (-1, -1), 4), ("RIGHTPADDING", (0, 0), (-1, -1), 6),
                           ("TOPPADDING", (0, 0), (-1, -1), 4), ("BOTTOMPADDING", (0, 0), (-1, -1), 4.5)]))
    S.append(t)
    S.append(Spacer(1, 11))


def FIGURE(fname, caption, w=6.0):
    FIGNO[0] += 1
    from PIL import Image as PI
    p = os.path.join(FIG, fname)
    im = PI.open(p)
    h = w * im.size[1] / im.size[0]
    S.append(KeepTogether([Spacer(1, 4), Image(p, width=w * inch, height=h * inch), Spacer(1, 6),
                           Paragraph("<font name='Sans-Demi' color='#2b3238'>Figure %d.</font>  %s" % (FIGNO[0], T(caption)),
                                     cap)]))


def ARGS(rows):
    TABLE([["Argument", "Description"]] + rows, [1.75, 4.65])


# ======================================================================
# Cover
S.append(Spacer(1, 1.35 * inch))
P("SedArchPostPro", ParagraphStyle("ct", fontName="Sans-Demi", fontSize=44, leading=50, textColor=INK))
S.append(Spacer(1, 4))
P("4D viewer and post-processing tools for SedArch models", ParagraphStyle("cs", fontName="Sans", fontSize=17, leading=22,
                                                       textColor=ACCENT))
S.append(Spacer(1, 30))
S.append(Image(os.path.join(FIG, "cover.png"), width=6.5 * inch, height=6.5 * inch * 2.4 / 7.2))
S.append(Spacer(1, 30))
P("USER GUIDE", ParagraphStyle("cu", fontName="Sans-Demi", fontSize=10, leading=13, textColor=MUTED))
P("December 2026", ParagraphStyle("cd", fontName="Sans", fontSize=10, leading=13, textColor=MUTED))

# Contents
S.append(NextPageTemplate("body"))
S.append(PageBreak())
S.append(Title("Contents"))
P("Contents", h1)
S.append(Rule(ACCENT, 1.4, 0.55 * inch, after=14))
toc = TableOfContents()
toc.levelStyles = [toc1, toc2]
toc.dotsMinLevel = 0
S.append(toc)

# ======================================================================
CHAP("Introduction")
P("SedArchPostPro is a 4D viewer and a set of post-processing tools for SedArch models. SedArch simulates the "
  "deposition and erosion of sediment through time and writes the result as a grid file (" + M(".grid") +
  ", or " + M(".gridb") + " in binary form): a stack of surfaces, one per time step, with the sediment "
  "composition of every layer between them. SedArchPostPro shows that model in 3D through time and takes it "
  "further. It places the model at its "
  "present-day depth, adds porosity and permeability, extracts wells and sub-models, computes averages and "
  "statistics, draws Wheeler diagrams with systems tracts, measures fault throw and growth strata, and exports the model for ParaView, as NetCDF and in the formats used by other geological and "
  "geostatistical software.", lead)
P("None of the tools is needed to run SedArch. All twelve are one program; each tool does a single job, reads "
  "and writes plain files, and can be combined with the others in scripts. The window (chapter 3) holds the "
  "3D viewer and a form for every tool, so a model can be viewed, processed and exported in one place.")

H2("A typical workflow")
P("Figure 1 shows how the tools fit together. A SedArch result is usually first placed in depth with fitdepth "
  "and given rock properties with rockprops. The result is then sampled, cut, averaged, regridded or converted "
  "for use elsewhere. When SedArch is run many times with varied input (a Monte Carlo study), mcstats "
  "summarises the runs. wheeler, sedfault and structure interpret the stratigraphy and structure of a "
  "result: its sequences and systems tracts along a section, the growth of its faults, and its folds, "
  "thrusts and erosion. Every tool except mcstats also accepts a SedArch result directly, so the order can "
  "be adapted to the data available and the purpose of the study.")
FIGURE("workflow.png", "How the SedArchPostPro tools are used with SedArch. Grey arrows: every tool on the right "
       "also accepts the SedArch result directly.", w=5.5)

H2("The tools")
TABLE([["Tool", "What it does", "Writes"],
       ["fitdepth", "Fits a model to present-day base, top or isopach surfaces and optionally adds an overburden.",
        "grid model"],
       ["rockprops", "Adds layer thickness, depth of deposition, burial, porosity and permeability.", "grid model"],
       ["wells", "Extracts synthetic vertical wells at given X–Y locations.", "xyz text"],
       ["crop", "Cuts out a rectangular part of a model, optionally a range of layers.", "grid model"],
       ["avgmaps", "Computes thickness-weighted vertical averages over a range of layers.", "grid maps"],
       ["regrid", "Resamples one property onto a regular 3-D grid of equal cells.", "GSLIB / grid"],
       ["modelexport", "Exports a model for ParaView (3-D grids, time series) or as NetCDF.", "VTK, NetCDF"],
       ["gpmexport", "Converts a model to an HDF5 file in the GPM layout.", "HDF5"],
       ["mcstats", "Combines many model runs into mean and standard-deviation models.", "grid model"],
       ["wheeler", "Draws the Wheeler diagram of a section and finds the systems tracts and key surfaces.",
        "figure, CSV"],
       ["sedfault", "Measures throw, throw rate and growth strata along fault traces.", "figure, CSV"],
       ["structure", "Measures folds, thrust slip, exhumation and sediment buried under thrusts along a row.",
        "figure, CSV"]],
      [1.05, 4.25, 1.1])

# ======================================================================
CHAP("Getting started")
H2("Requirements")
B(["Python 3.10 or later.",
   "NumPy; h5py for gpmexport.",
   "The " + M("sedarch") + " package of SedArch (folder " + M("SedArch_Python_GUI_v1") + " of the same "
   "repository), whose grid and TOML readers SedArchPostPro uses. It is found automatically when the two folders "
   "sit side by side, as in the repository; otherwise add its folder to " + M("PYTHONPATH") + "."])
P("For the window (chapter 3) also PySide6, PyOpenGL and matplotlib, and a graphics card with OpenGL 3.3; "
  "SciPy is optional and only used to browse " + M(".nc") + " files in it. The launchers "
  + M("run_sedarchpostpro.sh") + ", " + M(".command") + " and " + M(".bat") + " install all of these in a "
  "private environment on the first run.")
P("No other package is needed: modelexport writes VTK and NetCDF files itself. "
  "SedArchPostPro needs no installation step: the folder " + M("sedarchpostpro") + " only has to be on Python’s "
  "module search path.")

H2("Running a tool")
P("All tools are one program, started through the package, followed by the tool name and its arguments:")
CODE("python3 -m sedarchpostpro <tool> <arguments ...>")
P("Python finds the package when the current folder contains the " + M("sedarchpostpro") + " folder, or when "
  "the folder that contains it is listed in the " + M("PYTHONPATH") + " environment variable. Setting "
  + M("PYTHONPATH") + " once lets you run the tools from any working folder:")
CODE("export PYTHONPATH=/path/to/folder/containing/sedarchpostpro\n"
     "python3 -m sedarchpostpro fitdepth model.grid surfaces.toml model_depth.grid")
P("Running " + M("python3 -m sedarchpostpro") + " without a tool name lists the tools with a one-line "
  "description; " + M("python3 -m sedarchpostpro &lt;tool&gt; --help") + " describes a tool: what it does, "
  "its arguments and an example parameter file.")

H2("Conventions shared by all tools")
B(["<b>Arguments.</b> Each tool takes the arguments given in its chapter. With wrong or missing arguments it "
   "prints a short usage line and stops without reading or writing anything (exit code 2).",
   "<b>Files.</b> Models are read from and written to " + M(".grid") + " (text) or " + M(".gridb") +
   " (binary) files; the name of each file says which. Parameter files are TOML files (" + M(".toml") + ").",
   "<b>Messages.</b> Progress messages go to standard output. An error stops the tool with one line on "
   "standard error, " + M("&lt;tool&gt; error: …") + ", that names the file and, for a parameter, the key; "
   "the exit code is then 1.",
   "<b>Output files</b> are overwritten without asking. The one exception is mcstats, which merges new runs "
   "into an existing statistics file."])

H2("Quick start with the example models")
P("The folder " + M("sedarchpostpro/input") + " contains the results of the seven SedArch example models (" +
  M("&lt;model&gt;.gridb") + "), the parameter files of each tool for each of them, a second run of the "
  "dispersion model, " + M("dispersion_run2.gridb") + ", for mcstats, and the relay ramp rift model with its "
  "fault traces for sedfault, and a thrust stack model, " + M("thrust_stack.gridb") + ", for structure. The examples in this guide use the "
  "dispersion model, " + M("dispersion.gridb") + " (61 × 41 nodes, 100 m apart, 101 time steps, two "
  "sea-level cycles). The commands below run every tool on it and write the results to a new folder " +
  M("work") + ". Run them from the folder that contains " + M("sedarchpostpro") + "; the paths in " +
  M("dispersion_fitdepth_parm.toml") + " are relative to it. For another model, replace "
  + M("dispersion") + " by its name; models with three sediment types use " + M("rockprops_3sed_parm.toml") + ".")
CODE('sc() { python3 -m sedarchpostpro "$@"; }      # shorthand for this session\n'
     "I=sedarchpostpro/input\n"
     "mkdir -p work\n"
     "sc fitdepth    $I/dispersion.gridb $I/dispersion_fitdepth_parm.toml work/depth.gridb\n"
     "sc rockprops   $I/dispersion.gridb $I/rockprops_parm.toml work/post.gridb\n"
     "sc wells       work/depth.gridb    $I/dispersion_wells_parm.toml work/wells.xyz\n"
     "sc crop        $I/dispersion.gridb work/part.gridb 10 30 10 30\n"
     "sc avgmaps     $I/dispersion.gridb work/average.gridb 20 80\n"
     "sc regrid      $I/dispersion.gridb $I/regrid_parm.toml work/grid.gslib\n"
     "sc modelexport work/post.gridb work/model.pvd work/model.nc\n"
     "sc gpmexport   $I/dispersion.gridb work/model.hdf5\n"
     "sc mcstats     work/stats.gridb $I/dispersion.gridb $I/dispersion_run2.gridb\n"
     "sc wheeler     $I/dispersion.gridb work/wheeler\n"
     "sc sedfault    $I/relay_ramp_rift.gridb $I/relay_ramp_rift_faults.txt work/faults\n"
     "sc structure   $I/thrust_stack.gridb work/structure --x 5000 10000")
P("The folder " + M("sedarchpostpro/output") + " holds the results of the commands listed in " +
  M("sedarchpostpro/input/readme.txt") + "; " + M("python3 -m sedarchpostpro.verify") + " runs them again for all seven "
  "models, the relay ramp rift and the thrust stack (85 results; for wheeler, sedfault and structure "
  "the tables) and checks that every result is identical, byte for byte. The figures in this guide "
  "were made from the dispersion model and its results, those of sedfault from the relay ramp rift and those of structure from the thrust stack.")

# ======================================================================
CHAP("The SedArchPostPro window")
P("The window shows a model in 3D through time and runs the same tools from forms, keeps a log of every run "
  "and shows the results, so a model can be viewed, processed and checked without typing commands. Every "
  "tool run is an ordinary command, shown in the window, so it can be repeated from the command line with "
  "the same result.", lead)
CODE("python3 -m sedarchpostpro.gui [--workdir folder] [--tool name] [file]")
P("A file given on the command line is opened in the 3D viewer; " + M("--tool") + " selects the tool shown "
  "first. The window remembers the last working folder and tool. It has two tabs, " + M("3D Viewer") +
  " and " + M("Post-Processing") + ".")

H2("3D Viewer")
P("The 3D viewer shows the surfaces of every time step, coloured by lithology (the sediment fractions mixed "
  "with the colours of the legend), elevation, thickness, one sediment fraction or any map of the model. "
  "Players step through the time steps and through the layers; three cross-sections (map, X–Z and Y–Z) "
  "follow the time step, and a chart shows the sea-level curve. Besides SedArch results (" + M(".grid") +
  ", " + M(".gridb") + ") it opens SedArch run files (" + M(".toml") + "), HDF5 model results, and surfaces "
  "of other programs: X Y Z points, IRAP, Surfer, ESRI ASCII and ZMAP+ grids.")
P(M("File ▸ Export") + " writes the open model:")
TABLE([["Menu item", "Writes"],
       ["GPM HDF5…", "The HDF5 file of gpmexport (chapter 12)."],
       ["ParaView / NetCDF…", "The .pvd time series, .vts final state or .nc file of modelexport "
                              "(chapter 11)."],
       ["QGIS GeoTIFF…", "One GeoTIFF per property, one band per time step, in the model's world "
                         "coordinates (rotation kept), with an optional EPSG code."],
       ["CSV of Properties…", "One CSV per property: node IX, IY, world X, Y and a column per time step."],
       ["Image…", "A picture of the 3D view."]],
      [1.6, 4.8], mono=())
P("The GPM, ParaView and NetCDF files are byte for byte those of the tools for the same result.")

H2("Post-Processing")
P("The Post-Processing tab has a form for every tool. A model opened in the 3D viewer becomes the input of the forms "
  "(also " + M("Post-Processing ▸ Use the Open Model as Tool Input") + "), and " + M("Show in 3D Viewer") + " opens a "
  "result of a tool (" + M(".grid") + ", " + M(".gridb") + ", " + M(".hdf5") + ") in the 3D viewer. The "
  + M("Post-Processing") + " menu goes straight to the form of each tool.")
FIGURE("gui.png", "The Post-Processing tab: tools (left), the form, command and log of rockprops (middle) and the "
       "porosity of the result in the output viewer (right).", w=6.4)

H2("Working folder")
P("At the top is the working folder, the folder the tools run in. Relative paths in the forms and in "
  "parameter files are relative to it. The default is the folder that holds " + M("sedarchpostpro") + "; "
  "there the forms start filled in with the example files of " + M("sedarchpostpro/input") + " and write their "
  "results to " + M("work/") + ".")

H2("Tool forms")
B(["<b>Files.</b> Each form has fields for its input and output files, with a button to choose a file and a "
   + M("View") + " button that opens the file in the viewer.",
   "<b>Parameters.</b> Tools that read a parameter file (fitdepth, rockprops, {wells}, regrid) take their "
   "parameters in the form: a table of the sediment types for rockprops, a list of wells for {wells}, fields "
   "for the others. When the tool runs, the form is written to " + M("&lt;output&gt;_parm.toml") + " beside "
   "the output. " + M("Load from file…") + " fills the form from an existing parameter file; "
   + M("Save to file…") + " saves it elsewhere.",
   "<b>Help in the form.</b> rockprops offers " + M("Match input") + " to give the table one row per "
   "sediment type of the input; {wells} can add wells by clicking on the map in the viewer; mcstats takes a "
   "list of runs and can start new statistics or add to an existing file; wheeler fills the section with "
   "the middle row of its input.",
   "<b>Command.</b> Below the form is the command the form gives. It is updated with every change; while "
   "something is missing, it says what, and " + M("Run") + " is disabled."])

H2("Running and the log")
P(M("Run") + " runs the tool, " + M("Stop") + " ends it, and " + M("Tool help") + " shows the tool’s help "
  "text. The log shows the command and everything the tool prints, errors in red and warnings in orange, and "
  "ends with the exit code and the run time. After a successful run the outputs are opened in the viewer.")

H2("The viewer")
TABLE([["File", "Shown as"],
       [".grid, .gridb", "Maps of every property, with a time-step slider, colour scales and a choice of world "
                         "or grid coordinates; zoom, pan and save from the toolbar."],
       [".xyz", "The wells: a property against depth for each well, and the table of values."],
       [".hdf5, .nc", "A tree of the datasets or variables with their attributes, and a plot or table of the "
                      "selected one (needs h5py or SciPy)."],
       [".vts, .pvd", "The XML header; " + M("Open in ParaView") + " opens the file in ParaView."],
       [".png", "The figure, scaled to the panel."],
       [".csv", "Text: the table."],
       ["other", "Text."]],
      [1.3, 5.1], mono=(0,))
P(M("Open…") + " shows any file, " + M("Reload") + " reads the shown file again and " + M("Open outside") +
  " opens it with the program the system uses for its type.")

# ======================================================================
CHAP("Result and parameter files")
P("All tools work on SedArch models stored in grid files. This chapter describes how a model is organised, "
  "how the tools read grid files and TOML parameter files, and how numbers are written.", lead)

H2("The model grid")
P("A model is defined on a regular grid of nodes (Figure 2a). The nodes are numbered i = 0, 1, … along each "
  "row and j = 0, 1, … from row to row. Every surface and every property is stored as a 2-D array with one "
  "value per node.")
TABLE([["Keyword", "Meaning"],
       ["CELLSIDE", "Distance between neighbouring nodes, in both directions."],
       ["XORIGIN, YORIGIN", "Map coordinates of node (0, 0)."],
       ["ROTATION", "Rotation of the grid about node (0, 0), in degrees. Positive values turn the rows "
                    "clockwise, negative values counter-clockwise. With ROTATION = 0, rows run West to East "
                    "and successive rows go South to North."]],
      [1.5, 4.9])
FIGURE("model_geometry.png", "(a) The model grid in plan view. (b) Surfaces and layers in a section along one "
       "row of nodes. Each surface S<sub>k</sub> is the top of the model at the end of time step k; layer k "
       "is the sediment deposited during that step. A later surface can cut into older layers.")

H2("Surfaces, layers and time steps")
P("A SedArch result holds one surface for every time step. The first, " + M("BATHYMETRY") + ", is the "
  "basement S<sub>0</sub>; the surface at the end of each later step is named after its time in ka, for "
  "example " + M("SURFACE_P200") + " for 200 ka (" + M("N") + " marks a negative time, " + M("P") + " a "
  "positive one, and " + M("p") + " a decimal point). The tools read all of them, whatever their names, as "
  "the surfaces S<sub>0</sub> … S<sub>n−1</sub> in file order, and write the same names. The space between "
  "S<sub>k−1</sub> and S<sub>k</sub> is layer k. The composition of layer k is given by the sediment "
  "fractions " + M("SED1") + ", " + M("SED2") + ", …, which add up to 1. Sediment types are ordered by grain "
  "size, given in " + M("SED_DIAMETERS") + ". The fractions stored with the bathymetry describe the basement.")
P("Because a later step can erode earlier deposits, a surface as it exists today is the original surface "
  "clipped by all younger ones. The preserved thickness of layer k is therefore")
EQ("thick<sub>k</sub> = max( 0, min( S<sub>k</sub>, S<sub>k+1</sub>, …, S<sub>n−1</sub> ) − "
   "S<sub>k−1</sub> ),&nbsp;&nbsp;&nbsp; thick<sub>0</sub> = 0")
P("where n is the number of surfaces. rockprops and avgmaps use this definition. Figure 3 shows the example "
  "model in section.")
FIGURE("model_section.png", "The example model along row 20. Top: sand fraction (SED1 + SED2) of each layer. "
       "Bottom: the layer number, which is also the time step in which the sediment was deposited. The "
       "basement is shown in grey.")

H2("Other records in a model file")
TABLE([["Keyword", "Occurs", "Content"],
       ["TITLE", "once", "Name of the model."],
       ["SED_DIAMETERS", "once", "Grain diameter of each sediment type (mm), coarsest first."],
       ["TIME", "per step", "Time at the end of the step (ka)."],
       ["SEALEVEL", "per step", "Sea level at the end of the step."],
       ["TECTONICS", "per step", "Optional. Cumulative vertical movement. Where a tool works with present "
                                 "positions, the last TECTONICS array is added to every surface."],
       ["…_MAP", "per step", "Optional maps of the processes (waves, flow), carried along by the tools."]],
      [1.4, 0.85, 4.15])

H2("Grid files")
P("A " + M(".grid") + " file is plain text: a list of records, each a keyword and a value. The rules below "
  "matter mostly when you read or edit a file by hand.")
NUM(["Everything from the first " + M("!") + " on a line is a comment.",
     "A line containing " + M("=") + " (outside quotes) starts a record. The keyword is the text before the "
     + M("=") + "; the value starts after it and continues up to the next record.",
     "A value in double quotes is text, such as the " + M("TITLE") + ". Any other value is numbers.",
     "One line of numbers is a single value or a list (" + M("TIME") + ", " + M("SED_DIAMETERS") + "). "
     "Several lines are a 2-D array: each line is one row of nodes (i increasing to the right) and the lines "
     "follow each other with increasing j, south row first. One blank line separates the layers of a 3-D "
     "array.",
     "The time steps follow each other: " + M("TIME") + ", " + M("SEALEVEL") + ", the surface and the maps of "
     "step 0, then those of step 1, and so on. A map that a step lacks has no value there."])
P("A " + M(".gridb") + " file holds the same records in binary form, every value as a 32-bit float. Text files "
  "write numbers with 7 significant digits, so the two forms differ by rounding only; the binary one is "
  "smaller and faster to read. Every tool reads both forms, and writes the form its output name asks for; "
  "rockprops, for instance, can turn a text result into a binary one.")

H2("Parameter files")
P("fitdepth, rockprops, wells and regrid read their parameters from a TOML file: lines " + M("key = value") +
  ", comments starting with " + M("#") + ", strings in double quotes, " + M("true") + " and " + M("false") +
  ", arrays in square brackets, and repeated tables such as " + M("[[sediment]]") + ". The file is checked "
  "before the tool starts: an unknown key, a value of the wrong type or a missing required value stops the "
  "tool with a message naming the file and the key. " + M('include = "common.toml"') + " adds the keys of "
  "another file that the file does not set itself. A file named in a parameter file is looked for in the "
  "working folder first, then in the folder of the parameter file. A map is the name of a " + M(".grid") +
  " or " + M(".gridb") + " file, or its values in place, " + M("{ values = [[…], …] }") + ", one row of nodes "
  "per list from south to north. Each tool chapter lists its keys; the Reference appendix lists them all.")

H2("Numbers in output files")
P("Text grid files write every number of an array with 7 significant digits, right-aligned in columns of "
  "equal width; single values are written as " + M("NAME = value") + " with 10 significant digits. The text "
  "tables of wells and regrid use the formats given in their chapters.")

# ======================================================================
CHAP("fitdepth")
P("fitdepth places a SedArch model at its present-day position. It moves and stretches the sequence so that it "
  "matches a given base, top or isopach, and can add an overburden above it. It also reports how much the "
  "thickness had to change, as a check on the model.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro fitdepth model.grid params1.toml [params2.toml] result.grid")),
        ("Reads", "A model, and one or two of present_base, present_top and present_isopach."),
        ("Writes", "The model with new surfaces, and optionally an overburden layer.")])
FIGURE("fitdepth.png", "The example model before and after fitdepth, with present_top, present_isopach and "
       "overburden_top = 100 m. Colour: sand fraction.")

H2("Command line")
ARGS([[M("model.grid"), "The model to adjust."],
      [M("params1.toml"), "Parameter file with one or two present-day maps, and optionally the "
                          "overburden value."],
      [M("params2.toml"), "Optional second parameter file, with a map not given in the first."],
      [M("result.grid"), "The adjusted model."]])

H2("Parameter files")
P("Together, the parameter files give one or two of the following maps, each a " + M(".grid") + " (or " +
  M(".gridb") + ") file holding one map with the same number of nodes as the model, or the values in place.")
TABLE([["Key", "Meaning"],
       ["present_base", "Present-day elevation of the base of the model (positive upward)."],
       ["present_top", "Present-day elevation of the top of the model."],
       ["present_isopach", "Present-day thickness of the model."]], [1.6, 4.8])
P("Either file can also give one of these single values:")
TABLE([["Key", "Meaning"],
       ["overburden_top", "Elevation of the top of a flat overburden."],
       ["overburden_thickness", "Thickness of an overburden above the new top of the model."]], [1.6, 4.8])
CODE('# Parameters of fitdepth: present-day surfaces (.grid files) and overburden\n'
     'present_top = "sedarchpostpro/input/dispersion_present_top.grid"\n'
     'present_isopach = "sedarchpostpro/input/dispersion_present_isopach.grid"\n'
     "overburden_top = 100")
NOTE("Giving both overburden_top and overburden_thickness is an error, and so is giving all three maps or "
     "the same map twice.")

H2("How it works")
P("Let S<sub>0</sub> … S<sub>n−1</sub> be the surfaces of the model, with the TECTONICS of the last step added "
  "if present. At every node fitdepth first finds the base B<sub>0</sub> and the thickness T<sub>0</sub> of "
  "the model as it is:")
EQ("B<sub>0</sub> = min( S<sub>0</sub>, …, S<sub>n−1</sub> ),&nbsp;&nbsp;&nbsp; "
   "T<sub>0</sub> = S<sub>n−1</sub> − B<sub>0</sub>")
P("It then works out the new base B and the new thickness I from the maps given; what is not given is kept "
  "from the model:")
TABLE([["Maps given", "New base B", "New thickness I"],
       ["present_top and present_isopach", "TOP − ISOPACH", "ISOPACH"],
       ["present_top and present_base", "BASE", "TOP − BASE"],
       ["present_base and present_isopach", "BASE", "ISOPACH"],
       ["present_top only", "TOP − T<sub>0</sub>", "T<sub>0</sub> (unchanged)"],
       ["present_base only", "BASE", "T<sub>0</sub> (unchanged)"],
       ["present_isopach only", "B<sub>0</sub> (unchanged)", "ISOPACH"]], [2.5, 1.95, 1.95], mono=())
P("Every surface is then stretched vertically between the new base and the new top, so that each layer "
  "keeps its share of the thickness:")
EQ("S′<sub>k</sub> = B + ( S<sub>k</sub> − B<sub>0</sub> ) · I / T<sub>0</sub>")
P("Where the model has no thickness (T<sub>0</sub> = 0), the surfaces are put at B and the whole thickness I "
  "goes into the layer of the last step. A thickness below 0 (a top below the base) stops the tool.")
P("The result is a copy of the model with the new surfaces. TIME, SEALEVEL and the maps are kept, except "
  "TECTONICS, which is now included in the surfaces. If an overburden is requested, one more step is added "
  "after the last one, one time step later and at the same sea level. Its surface is overburden_top (or the "
  "model top, where that is higher) or the model top plus overburden_thickness, and it contains equal "
  "fractions of every sediment type; the other maps have no value in that step.")

H2("Thickness check")
P("At the end of a run fitdepth compares the thickness of the model with the target at every node, "
  "d = T<sub>0</sub> − I, and prints two percentages:")
B(["<b>Thickness difference</b> = mean(d) / mean(I) × 100. A positive value means the model is thicker than "
   "the target.",
   "<b>Spread</b> = standard deviation(d) / mean(I) × 100: how much the shape of the model differs from "
   "the target."])
P("Both are 0 when only the top or the base is given. As a guide, the difference should stay below about "
  "10 % and the spread below about 20 %. Compaction can legitimately make the present-day thickness smaller "
  "than the deposited one, so the values should be judged against the aims of the study.")

# ======================================================================
CHAP("rockprops")
P("rockprops adds rock properties to a model: the preserved thickness of every layer, the water depth at "
  "deposition, the burial depth, porosity, and horizontal and vertical permeability. Run fitdepth first when "
  "the properties should reflect present-day burial, including an overburden.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro rockprops model.grid parameters.toml result.grid")),
        ("Reads", "A model, and porosity and permeability parameters for each sediment type."),
        ("Writes", "The model with the maps THICKNESS, DEPO_LEVEL, BURIAL, POR, PERMH and PERMV added to "
                   "every time step.")])
FIGURE("rockprops.png", "Porosity and horizontal permeability of the example model, and the compaction curves "
       "of the four pure sediments defined in the example parameter file.")

H2("Command line")
ARGS([[M("model.grid"), "The model, usually after fitdepth."],
      [M("parameters.toml"), "Porosity and permeability parameters."],
      [M("result.grid"), "A copy of the model with the new properties added."]])

H2("Parameter file")
P("The file holds one " + M("[[sediment]]") + " table per sediment type, in SED1, SED2, … order, each with "
  "the values of the <i>pure</i> sediment:")
TABLE([["Key", "Meaning"],
       ["porosity_0", "Porosity (fraction) at deposition, below 1."],
       ["porosity_1000", "Porosity at 1000 m burial. Must be smaller than porosity_0."],
       ["perm_0", "Horizontal permeability (mD) at deposition."],
       ["perm_1000", "Horizontal permeability at 1000 m burial."],
       ["perm_ratio", "Ratio of horizontal to vertical permeability after burial (default 1)."]], [1.4, 5.0])
CODE("[[sediment]]          # SED1, coarse sand\n"
     "porosity_0 = 0.40     # porosity at deposition\n"
     "porosity_1000 = 0.35  # porosity at 1000 m\n"
     "perm_0 = 1000         # permeability (mD) at deposition\n"
     "perm_1000 = 900       # permeability (mD) at 1000 m\n"
     "perm_ratio = 1        # horizontal / vertical\n\n"
     "[[sediment]]          # SED2\n"
     "porosity_0 = 0.30\n...")
NOTE("All values must be above 0. The number of tables must equal the number of sediment types in the "
     "model. Below, f<sub>i</sub> is the fraction of sediment i in a layer and φ0<sub>i</sub>, "
     "φ1<sub>i</sub>, k0<sub>i</sub>, k1<sub>i</sub> and r<sub>i</sub> are its porosity_0, porosity_1000, "
     "perm_0, perm_1000 and perm_ratio.")

H2("Thickness, depth and burial")
P("For every node and time step k:")
B(["<b>THICKNESS</b> = thick<sub>k</sub>, the preserved thickness of the layer (0 for the basement).",
   "<b>DEPO_LEVEL</b> = SEALEVEL<sub>k</sub> − S<sub>k</sub> (minus TECTONICS<sub>k</sub> if present): the "
   "water depth at deposition, positive below sea level.",
   "<b>BURIAL</b> = ½ thick<sub>k</sub> + Σ<sub>m&gt;k</sub> thick<sub>m</sub>: the thickness of sediment above "
   "the middle of the layer, including any overburden."])

H2("Porosity")
P("The porosity of a mixture at deposition is found by filling the pores of coarser grains with finer ones "
  "(grain sizes from " + M("SED_DIAMETERS") + "). Starting with the coarsest fraction, whose pore volume is "
  "V = f<sub>1</sub>p<sub>1</sub> / (1 − p<sub>1</sub>), each finer fraction f with pure porosity p and "
  "diameter d is added in turn:")
NUM(["The space it can fill is A = ½ ( V − V · d / d<sub>prev</sub> ), where d<sub>prev</sub> is the diameter "
     "of the previous fraction. Its own volume is f plus its pores, V<sub>n</sub> = f p / (1 − p).",
     "If f + V<sub>n</sub> ≤ A, it fits in the pores: V becomes V − f.",
     "Otherwise, with r = ( f + V<sub>n</sub> − A ) / ( f + V<sub>n</sub> ), V becomes "
     "V − (1 − r) f + r V<sub>n</sub>."])
P("The porosity at deposition is φ<sub>0</sub> = V / (1 + V). It then decreases exponentially with burial, "
  "over a compaction length L (m) mixed from those of the pure sediments:")
EQ("φ = φ<sub>0</sub> · exp( −BURIAL / L ),&nbsp;&nbsp;&nbsp; L = Σ f<sub>i</sub> L<sub>i</sub>,"
   "&nbsp;&nbsp;&nbsp; L<sub>i</sub> = 1000 / ln( φ0<sub>i</sub> / φ1<sub>i</sub> )")
P("so that a pure sediment buried 1000 m deep has porosity φ1<sub>i</sub>.")

H2("Permeability")
P("Horizontal permeability follows a power law of porosity through two points of the mixture, at deposition "
  "and at 1000 m. The values of the mixture are weighted by fraction:")
EQ("p<sub>0</sub> = Σ f<sub>i</sub> φ0<sub>i</sub>,&nbsp; p<sub>1</sub> = Σ f<sub>i</sub> φ1<sub>i</sub>,&nbsp; "
   "k<sub>0</sub> = Σ f<sub>i</sub> k0<sub>i</sub>,&nbsp; k<sub>1</sub> = Σ f<sub>i</sub> k1<sub>i</sub>")
EQ("x = ln( k<sub>0</sub> / k<sub>1</sub> ) / ln( p<sub>0</sub> / p<sub>1</sub> ),&nbsp;&nbsp;&nbsp; "
   "PERMH = k<sub>0</sub> ( φ / p<sub>0</sub> )<super>x</super>")
P("PERMH is 0 where any of p<sub>0</sub>, p<sub>1</sub>, k<sub>0</sub>, k<sub>1</sub> and φ is zero, or where "
  "p<sub>0</sub> = p<sub>1</sub>. Vertical permeability uses the same law with harmonic means, and the "
  "ratio applies to the buried point:")
EQ("k<sub>0</sub>′ = 1 / Σ ( f<sub>i</sub> / k0<sub>i</sub> ),&nbsp;&nbsp;&nbsp; "
   "k<sub>1</sub>′ = 1 / Σ ( f<sub>i</sub> r<sub>i</sub> / k1<sub>i</sub> ),&nbsp;&nbsp;&nbsp; "
   "PERMV = k<sub>0</sub>′ ( φ / p<sub>0</sub> )<super>x′</super>")
P("where x′ comes from the points (p<sub>0</sub>, k<sub>0</sub>′) and (p<sub>1</sub>, k<sub>1</sub>′). A pure "
  "sediment thus has perm_0 at deposition and perm_1000 (horizontal) and perm_1000 / perm_ratio (vertical) "
  "at 1000 m. The law has the form proposed by Wyllie and Rose, without the irreducible water saturation "
  "term. Because mixtures pack more tightly than their components, they come out with lower porosity and "
  "permeability.")

# ======================================================================
CHAP("wells")
P("{wells} extracts synthetic vertical wells from a model. For each well location it lists, for every time "
  "step, the elevation of the surface and the value of every property. Use a model processed by fitdepth to get "
  "present-day depths.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro wells model.grid wells.toml result.xyz")),
        ("Reads", "A model, and a list of well coordinates."),
        ("Writes", "One text file containing all the wells.")])
FIGURE("wells.png", "The two wells of the example in map view (left) and the sediment fractions found in "
       "each well, layer by layer (right).")

H2("Command line")
ARGS([[M("model.grid"), "The model. Its grid position (CELLSIDE, XORIGIN, YORIGIN, ROTATION) places the "
                       "wells."],
      [M("wells.toml"), "Parameter file with the well coordinates."],
      [M("result.xyz"), "The output file."]])

H2("Parameter file")
P("The file contains " + M("wells") + ": an array of [X, Y] pairs, the map coordinates of the wells.")
CODE("# Virtual wells for wells: X and Y world coordinates (m)\nwells = [\n  [3120, 2480],\n  [4920, 1520],\n]")

H2("How it works")
P("Each well is converted to a position (u, v) in grid units, which need not fall on a node:")
EQ("u = ( dx cos a − dy sin a ) / CELLSIDE,&nbsp;&nbsp; v = ( dx sin a + dy cos a ) / CELLSIDE")
P("with dx = X − XORIGIN, dy = Y − YORIGIN and a = ROTATION. A well outside the grid is left out with a "
  "message; the others keep their numbers. The surfaces, with the TECTONICS of the last step added if "
  "present, and every map of every time step are interpolated bilinearly from the four nodes around the "
  "well.")

H2("Output file")
P("The file is a text table. A header line starting with " + M("#") + " names the columns; then comes one "
  "line per well and time step, from the base up: the well number, X and Y (2 decimals), the step, its time "
  "(ka), the elevation z of the surface (3 decimals) and the value of every map (6 significant digits). "
  "Wells are separated by a blank line.")
CODE("# well x y step time z SED1 SED2 SED3 SED4\n"
     "1 3120.00 2480.00 0 0 -92.488 0.25 0.25 0.25 0.25\n"
     "1 3120.00 2480.00 1 20 -91.742 0 1 0 0\n"
     "...")

# ======================================================================
CHAP("crop")
P("crop cuts a smaller model out of a larger one: a rectangle of nodes and, optionally, a range of "
  "layers. Use it to trim the edges of a model or to work on the part that matters.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro crop model.grid result.grid [xmin xmax ymin ymax [zmin zmax]]")),
        ("Reads", "A model."),
        ("Writes", "A model of the same form, cropped.")])
FIGURE("crop.png", "Extracting nodes 10–30 in both directions from the example model. Right: a section "
       "through the extracted model; node numbers start again from 0.")

H2("Command line")
ARGS([[M("model.grid"), "The model."],
      [M("result.grid"), "The extracted model."],
      [M("xmin xmax ymin ymax"), "Optional. First and last node, counted from 0 and both included, along i "
                                 "and along j. Without them, the whole area is kept."],
      [M("zmin zmax"), "Optional, only together with the four previous values. First and last time step to "
                       "keep (step 0 is the basement)."]])
P("A limit outside the grid stops the tool, and each range must contain at least two nodes or steps.")

H2("How it works")
P("The surfaces are taken as they lie at the end of the run: the TECTONICS of the last step, if present, is "
  "added to every surface and TECTONICS itself is left out. Every surface and map is then cut to the "
  "rectangle and to the steps zmin … zmax, with their TIME and SEALEVEL; the first step kept becomes the "
  "basement of the new model. XORIGIN and YORIGIN are moved to the map position of the new node (0, 0), so "
  "the extracted model lies where it was; CELLSIDE and ROTATION are kept.")

# ======================================================================
CHAP("avgmaps")
P("avgmaps computes thickness-weighted vertical averages of every property over a range of layers. The result "
  "is a set of maps: the total thickness of the range, and the average of each property.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro avgmaps model.grid result.grid [m n]")),
        ("Reads", "A model."),
        ("Writes", "THICKNESS and one NAME_AVG map per map of the model.")])
FIGURE("avgmaps.png", "Averaging layers 2 to 8 of the example model. Top: the selected layers. Bottom: the "
       "average sediment fractions (stacked) and the thickness of the interval along the section.")

H2("Command line")
ARGS([[M("model.grid"), "The model."],
      [M("result.grid"), "The output file."],
      [M("m n"), "Optional. First and last layer to include, 1 ≤ m ≤ n. The basement (layer 0) is never "
                 "included, and n is limited to the last layer. Without them, all layers are averaged."]])

H2("How it works")
P("For every node, with thick<sub>k</sub> the preserved thickness of layer k and P<sub>k</sub> the value of a "
  "property in it:")
EQ("THICKNESS = Σ<sub>k=m…n</sub> thick<sub>k</sub>,&nbsp;&nbsp;&nbsp;&nbsp; "
   "NAME_AVG = Σ<sub>k=m…n</sub> P<sub>k</sub> thick<sub>k</sub> / THICKNESS")
P("NAME_AVG is 0 where THICKNESS ≤ 0.001. Every map of the model is averaged except TECTONICS. The file "
  "also holds CELLSIDE, XORIGIN, YORIGIN and ROTATION, so that the maps can be placed and viewed.")
NOTE("All properties, permeability included, are averaged arithmetically. For flow across layers, a harmonic "
     "average of PERMV would be more appropriate and has to be computed separately.")

# ======================================================================
CHAP("regrid")
P("regrid resamples one property of a model onto a regular 3-D grid of equal box-shaped cells. SedArch "
  "layers vary in thickness and can be cut by erosion; geostatistical, image-analysis and flow programs "
  "usually need a regular grid instead.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro regrid model.grid parameters.toml result.gslib")),
        ("Reads", "A model, and the grid parameters."),
        ("Writes", "A plain, grid or GSLIB file.")])
FIGURE("regrid_result.png", "SED2 of the example model on the SedArch layers (top) and after regridding "
       "with 10 m cells (bottom). Cells above the model surface get the empty value and are left blank.")

H2("Command line")
ARGS([[M("model.grid"), "The model. It must contain the surfaces and the property to resample."],
      [M("parameters.toml"), "Parameter file (required)."],
      [M("result.gslib"), "The output grid (any name; " + M(".gridb") + " only with headers = \"grid\")."]])

H2("Parameter file")
TABLE([["Key", "Meaning", "Default"],
       ["property", "Name of the map to resample, for example " + M('"SED2"') + ".", "required"],
       ["multiplicity", "Whole number m ≥ 1: number of new node intervals per original interval.", "1"],
       ["horizontalize", "false: keep the basement as it is. true: flatten the basement.", "false"],
       ["cell_thickness", "Thickness of the output cells (m). Must be greater than 0.", "required"],
       ["empty_value", "Value written for cells above the top of the model.", "−999"],
       ["headers", "Output layout: " + M('"plain"') + ", " + M('"grid"') + " or " + M('"gslib"') + ".",
        M('"grid"')]],
      [1.35, 4.15, 0.9])
CODE("# Parameters of regrid\n"
     'property = "SED2"      # name of the property to regularize\n'
     "multiplicity = 1       # old cell side / new cell side (integer)\n"
     "horizontalize = false  # horizontalize the base\n"
     "cell_thickness = 10    # m\n"
     "empty_value = -1\n"
     'headers = "gslib"      # plain (grid only), grid or gslib (SGeMS)')
FIGURE("regrid_concepts.png", "(a) multiplicity refines the grid in plan view: with nx × ny original nodes "
       "the output has ((nx−1)m+1) × ((ny−1)m+1) nodes. (b) horizontalize flattens the basement, so that a "
       "thin tilted sequence does not fill only a small part of the regular grid.")

H2("How it works")
NUM(["If TECTONICS is present, its last array is added to every surface.",
     "If horizontalize is true, the basement is subtracted from every surface, so that it becomes the plane 0.",
     "With multiplicity m &gt; 1, the surfaces and the property are interpolated bilinearly onto the finer "
     "nodes.",
     "The grid spans zmin to zmax, the lowest and highest values of all surfaces, in nz = round((zmax − zmin) / "
     "cell_thickness) layers (at least 1).",
     "At each node, the cell centred at z<sub>c</sub> = zmin + (iz + ½) · cell_thickness takes the value of the "
     "layer that holds z<sub>c</sub> between the eroded surfaces: layer k where S<sub>k−1</sub> &lt; "
     "z<sub>c</sub> ≤ S<sub>k</sub>. Below the basement surface it takes the basement value (step 0), above "
     "the top surface empty_value; a step without a value of the property also gives empty_value. Each value "
     "is taken at a point; there is no averaging over the cell."])

H2("Output file")
TABLE([["headers", "Layout"],
       ["plain", "The layers from bottom to top, each a block of lines (one line per row of nodes, south row "
                 "first), separated by blank lines."],
       ["grid", "A grid file with CELLSIDE (divided by the multiplicity), XORIGIN, YORIGIN, ROTATION, "
                "ZORIGIN (the bottom of the grid), CELL_THICKNESS and the property as a 3-D array (a " +
                M(".gridb") + " file, if the name ends so)."],
       ["gslib", "GSLIB (SGeMS): the title of the model, " + M("1") + " and the property name, each on its own "
                 "line, then one value per line, with i varying fastest, then j, then the layer from the "
                 "bottom up."]],
      [0.9, 5.5])
P("Values are written with 7 significant digits.")

# ======================================================================
CHAP("modelexport")
P("modelexport exports a model for viewing and analysis in other programs: as 3-D grids for ParaView, a "
  "ParaView time series that shows the model growing step by step, or a NetCDF file with all time steps. "
  "It accepts a SedArch result and the results of rockprops, crop, fitdepth and mcstats.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro modelexport model.grid out.pvd [out.vts out.nc ...] [--every n]")),
        ("Reads", "A model with surfaces, TIME and SEALEVEL, and any per-step maps."),
        ("Writes", "One or more of a ParaView time series, a VTK grid and a NetCDF file.")])
FIGURE("modelexport.png", "What modelexport reads and writes. The extension of each output name chooses the "
       "format; several outputs can be written in one run.")

H2("Command line")
ARGS([[M("model.grid"), "The model (" + M(".grid") + " or " + M(".gridb") + ")."],
      [M("out.pvd"), "ParaView time series: " + M("out.pvd") + " and the folder " + M("out_vts/") + " with one "
                     "3-D grid per time step (" + M("out_0000.vts") + ", …) and one sea-level plane per step ("
                     + M("out_sea_0000.vts") + ", …)."],
      [M("out.vts"), "VTK structured grid of the final state, all layers."],
      [M("out.nc"), "NetCDF file with all time steps."],
      [M("--every n"), "With " + M(".pvd") + ": write every n-th time step only; the last step is always "
                       "written."]])

H2("The 3-D grids")
P("The points of a grid are the nodes of the surfaces in world coordinates (XORIGIN, YORIGIN, ROTATION, "
  "CELLSIDE): the k-th layer of points is surface k, eroded by the later surfaces, starting with the "
  "bathymetry. Cell k lies between surfaces k and k + 1 and holds the layer deposited in step k + 1. In the "
  "time series, the grid of step t holds the layers deposited until then, with the surfaces as they were "
  "eroded at that time; step 0 is the bathymetry, one layer of flat cells holding the base fractions.")
TABLE([["Array", "Kind", "Content"],
       ["ELEVATION", "point", "Elevation of the node (m)."],
       ["SED1, …, POR, …", "cell", "Every per-step map of the model, the mean of the four corner values."],
       ["THICKNESS", "cell", "Thickness of the layer (m); 0 where it was eroded."],
       ["DEPOSITION_TIME", "cell", "Time of the step that deposited the layer (ka)."],
       ["LAYER", "cell", "Layer number, 1, 2, …"],
       ["DOMINANT_SED", "cell", "Sediment type with the largest fraction (1 = SED1, …)."],
       ["MEAN_DIAMETER", "cell", "Fraction-weighted mean grain diameter (mm)."],
       ["TIME, SEALEVEL", "field", "Time (ka) and sea level (m) of the step."]],
      [1.6, 0.6, 4.2])
P("In ParaView, open the " + M(".pvd") + " file and step through time; a " + M("Threshold") + " filter on "
  "THICKNESS &gt; 0 hides eroded layers. The files are XML with the values appended in binary.")

H2("The NetCDF file")
P("The NetCDF file (classic 64-bit offset format, CF-1.8 conventions) has the dimensions x, y (nodes) and "
  "time, and these variables:")
TABLE([["Variable", "Dimensions", "Content"],
       ["x, y", "x, y", "Distances along the grid rows and columns from the grid origin (m)."],
       ["time", "time", "Time of each step (ka)."],
       ["x_world, y_world", "y, x", "World coordinates of the nodes (m)."],
       ["sealevel", "time", "Sea level (m)."],
       ["surface", "time, y, x", "The surface written at the end of the step (step 0: bathymetry)."],
       ["horizon", "time, y, x", "The same surface eroded by all later surfaces."],
       ["thickness", "time, y, x", "Final thickness of the layer deposited in the step (step 0: 0)."],
       ["SED1, …", "time, y, x", "The per-step maps of the model; missing values are NaN."]],
      [1.5, 1.05, 3.85])
P("ParaView opens the file with its NetCDF (CF) reader; Python (xarray, netCDF4, SciPy), QGIS and other "
  "programs read it as well.")

# ======================================================================
CHAP("gpmexport")
P("gpmexport converts a model to an HDF5 file in the layout of GPM results (version 2.0.0.0), so it can be "
  "opened by software that reads that format. Besides the model itself, it computes erosion, depth of "
  "deposition and surface slopes for every time step. " + M("File ▸ Export ▸ GPM HDF5") + " in the 3D "
  "viewer writes the same file.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro gpmexport model.grid result.hdf5")),
        ("Reads", "A model with surfaces, TIME, SEALEVEL and SED_DIAMETERS."),
        ("Writes", "An HDF5 file.")])
FIGURE("gpmexport.png", "What gpmexport reads and writes. Shaded properties are computed by gpmexport.")

H2("Command line")
ARGS([[M("model.grid"), "The model (" + M(".grid") + " or " + M(".gridb") + ")."],
      [M("result.hdf5"), "The HDF5 file."]])

H2("Properties written")
P("Every time step t = 0 … n−1 of the model becomes one time step in the file. Each property is stored as 2-D "
  "grids with one row per row of nodes, in a table of references (row: time step, column: layer), with a "
  "table of constants and the minimum and maximum of every step. The properties, in this order, are:")
TABLE([["Property", "Content at time step t"],
       ["TOP", "One grid per surface j = 0 … t: the surface as it existed at time t, min(S<sub>j</sub>, …, "
               "S<sub>t</sub>)."],
       ["SEDk", "In column j = 1 … t the fractions of layer j; in column 0 the basement, a constant when "
                "uniform."],
       ["ERODABILITYk", "Copied from the model if present, otherwise grids of 1; the basement (column 0) "
                        "the constant 0.1."],
       ["EROSION", "min(0, S<sub>t</sub> − S<sub>t−1</sub>) for t ≥ 1: the amount eroded in step t, as a "
                   "negative number."],
       ["SEALEVEL", "No grid; the value for step t is stored in the property’s constants table."],
       ["DEPODEPTH", "S<sub>t</sub> − SEALEVEL<sub>t</sub>, positive above sea level."],
       ["TOP_SLOPE_X", "−(S<sub>t</sub>[i+1] − S<sub>t</sub>[i−1]) / (2 CELLSIDE) along a row; one-sided "
                       "differences at the edges. The constant 0 at step 0."],
       ["TOP_SLOPE_Y", "The same between rows."],
       ["TOP_SLOPE_MAG", "√( TOP_SLOPE_X<super>2</super> + TOP_SLOPE_Y<super>2</super> )."]],
      [1.5, 4.9])
P("A map called EROSION, DEPODEPTH or TOP_SLOPE_… that already exists in the model is copied instead of "
  "computed; an EROSION map of SedArch (" + M("[maps] erosion = true") + "), the eroded thickness as a "
  "positive number, is stored with the sign changed. The other maps of the model (for example waves, POR or PERMH) follow DEPODEPTH, one grid per "
  "time step in column 0, so TOP_SLOPE_X, _Y and _MAG are the last properties. Nodes without a value are "
  "written as ZNULL.")

H2("Other contents")
B(["<b>File attributes</b>: BASE_ERODABILITY = 0.1, COORD_SYS_REFERENCE, NODORDER = 0, NUMROWS and NUMCOLS, "
   "VERSION = “2.0.0.0”, ZNULL = −1e12 (the value of missing data).",
   "<b>Times</b>: AGESET and TIMESET = TIME × 1000 (years).",
   "<b>Sediments</b>: SED_DIAMETER = SED_DIAMETERS / 1000 (m), for every sediment type of the model; the "
   "sediment tables name them “Sediment k (d mm)” and give each a fixed identifier.",
   "<b>Corners</b>: XCORNERS and YCORNERS give the world coordinates of the four corner nodes, with "
   "XORIGIN, YORIGIN and ROTATION.",
   "<b>Ranges</b>: STATREF tables give the minimum and maximum of every property at every step, leaving "
   "out ZNULL.",
   "<b>HISTORY</b>: the program, the source file and the date of the export. With the environment variable "
   + M("SOURCE_DATE_EPOCH") + " set, that date is fixed and the file has the same bytes on every run."])
P("The file is written with h5py and opens in any HDF5 reader, such as h5py, h5dump or HDFView, and in the "
  "SedArchPostPro 3D viewer.")
P("For viewing alone, the 3D viewer displays grid files directly and shows details that the HDF5 layout "
  "cannot hold, such as local erosional features; the conversion is mainly useful to combine the model with "
  "other data. GPM is a trademark of SLB.", small)

# ======================================================================
CHAP("mcstats")
P("mcstats combines many runs of a model into a statistics model holding the mean and standard deviation of "
  "every property at every node and time step. It is meant for Monte Carlo studies, where SedArch is run many "
  "times with varied input.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro mcstats stats.grid run1.grid [run2.grid ...]")),
        ("Reads", "One or more models with the same dimensions and properties."),
        ("Writes", "A statistics model, created or updated.")])
FIGURE("mcstats.png", "mcstats merges each run into the statistics file, so runs can be added at any time.",
       w=5.6)

H2("Command line")
ARGS([[M("stats.grid"), "The statistics file. If it exists, the new runs are merged into it; delete it to "
                        "start again."],
      [M("run*.grid"), "One or more models, listed or given with a wildcard such as " + M("run_*.grid") + "."]])
NOTE("A model file name must not start with " + M("-") + ", and a model file must not be the statistics "
     "file.")

H2("How it works")
P("Each model counts as N runs, where N is its N_REALIZATIONS value (a statistics file of mcstats), or 1 for a "
  "single run. If the statistics file exists, it is read first and the models are merged into it. Two sets "
  "of runs (n<sub>1</sub> runs, mean m<sub>1</sub>, standard deviation s<sub>1</sub>) and (n<sub>2</sub>, "
  "m<sub>2</sub>, s<sub>2</sub>) are merged at every node and time step:")
EQ("m = ( n<sub>1</sub>m<sub>1</sub> + n<sub>2</sub>m<sub>2</sub> ) / ( n<sub>1</sub> + n<sub>2</sub> )")
EQ("s<super>2</super> = [ (n<sub>1</sub>−1) s<sub>1</sub><super>2</super> + (n<sub>2</sub>−1) "
   "s<sub>2</sub><super>2</super> + n<sub>1</sub>n<sub>2</sub> (m<sub>1</sub> − m<sub>2</sub>)<super>2</super>"
   " / ( n<sub>1</sub> + n<sub>2</sub> ) ] / ( n<sub>1</sub> + n<sub>2</sub> − 1 )")
P("This gives exactly the sample mean and standard deviation of all runs, whatever the order in which they "
  "are added. PERMH and PERMV, which spread over decades, are merged as logarithms (values below "
  "10<super>−10</super> count as 10<super>−10</super>): their mean is the geometric mean and their standard "
  "deviation the geometric one, a factor (1 for no spread). All models must have the same grid, number of "
  "steps and maps.")

H2("Output file")
P("Statistics are kept for TIME, SEALEVEL, the surfaces and every map of the runs (SED1, …, TECTONICS, and "
  "the maps of rockprops). Means keep the name; standard deviations get the suffix " + M("_STDV") + ", as in "
  + M("SED2_STDV") + ", " + M("SURFACE_P200_STDV") + " or " + M("TIME_STDV") + ". The file also holds "
  + M("N_REALIZATIONS") + ", and the title, grain sizes and grid position of the first model.")

# ======================================================================
CHAP("wheeler")
P("wheeler shows when and where sediment was deposited, kept and removed along a vertical section, and "
  "reads the systems tracts of sequence stratigraphy from the movement of the shoreline and the change of "
  "relative sea level.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro wheeler model.grid out [x0 y0 x1 y1] [options]")),
        ("Reads", "A SedArch result."),
        ("Writes", M("out.png") + " (figure), " + M("out_tracts.csv") + " (each time step) and " +
         M("out_cells.csv") + " (each time step and point of the section).")])
FIGURE("wheeler.png", "wheeler on the dispersion model, west to east through the middle row. Top: the section "
       "coloured by systems tract. Bottom: the Wheeler diagram (time against distance) with the shoreline "
       "and the key surfaces; at its right the tract of each step and the sea level.", w=6.0)

H2("Command line")
ARGS([[M("model.grid"), "The SedArch result."],
      [M("out"), "Name of the outputs, without extension: " + M("out.png") + ", " + M("out_tracts.csv") +
       " and " + M("out_cells.csv") + "."],
      [M("x0 y0 x1 y1"), "Ends of the section, in m from the grid origin. Default: west to east through "
                         "the middle row."],
      [M("--min-thickness t"), "Changes thinner than t (m) in a step count as a hiatus (default 0.01)."],
      [M("--smooth n"), "Running mean of the shoreline over n steps before the tracts are read."],
      [M("--no-figure"), "Write the tables only."]])

H2("How it works")
P("The section samples the nearest grid node every cell side between its ends; it is turned so that land is "
  "on the left. In every time step each point is one of four classes, from the net change of the surface "
  "in the step and from what is left of the layer at the end of the run:")
B(["<b>hiatus</b>: less than the minimum thickness deposited or eroded;",
   "<b>preserved</b>: deposited and still present at the end;",
   "<b>removed later</b>: deposited, but eroded by a later step;",
   "<b>erosion</b>: the surface was lowered."])
P("The shoreline is the first point along the section, from the land end, that lies below sea level (none "
  "when the land end itself is under water). Its move in "
  "a step and the relative sea-level change at it (sea level less the tectonic movement of the ground) give "
  "the tract of the step:")
TABLE([["Relative sea level", "Shoreline", "Tract"],
       ["falling", "any", "FSST, falling-stage systems tract"],
       ["rising", "landward (more than half a cell)", "TST, transgressive systems tract"],
       ["rising", "basinward, after an FSST", "LST, lowstand systems tract"],
       ["rising", "basinward, otherwise", "HST, highstand systems tract"],
       ["rising", "still", "the tract of the step before"]],
      [1.5, 2.3, 2.6], mono=())
P("Where the tract changes, the base of the new tract is a key surface: BSFR (basal surface of forced "
  "regression, start of an FSST), SB (sequence boundary, end of an FSST), MRS (maximum regressive surface, "
  "start of a TST) and MFS (maximum flooding surface, end of a TST); " + M("SB, MRS") + " where an FSST is "
  "followed directly by a TST. Steps without a shoreline on the section have no tract (" + M("-") + ").")

H2("Output files")
P(M("out_tracts.csv") + " has one row per time step: step, time (ka), sea level (m), the distance of the "
  "shoreline from the land end of the section (km), its move (km), the relative sea-level change (m), the "
  "tract and the key surface at its base. " + M("out_cells.csv") + " has one row per step and point: the "
  "position (x, y, distance along the section and from the land end), the class, the net change (m), the "
  "thickness kept at the end (m) and, for preserved deposits, the dominant sediment type.")

# ======================================================================
CHAP("sedfault")
P("sedfault measures how faults grow: the throw along each fault trace through time, its rate, and the "
  "growth strata, the layers that thicken from the up side to the down side of the fault.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro sedfault model.grid traces out [options]")),
        ("Reads", "A SedArch result and the fault traces: a run file (its " + M("[[fault]]") + " traces) or a "
                  "text file."),
        ("Writes", M("out.png") + " (figure), " + M("out_summary.csv") + " (each fault and step) and " +
         M("out_profiles.csv") + " (each step and point of the trace).")])
FIGURE("sedfault.png", "sedfault on the relay ramp rift: two overlapping normal faults that link after 40 ka. "
       "Throw and throw rate along each trace at six times, and the mean thickness of the layers on the down "
       "and up sides.", w=6.2)

H2("Command line")
ARGS([[M("model.grid"), "The SedArch result."],
      [M("traces"), "A run file (" + M(".toml") + ") whose " + M("[[fault]]") + " tables give the traces, or a "
                    "text file of x y rows (m from the grid origin), one block of rows per fault, the blocks "
                    "separated by blank lines; lines starting with " + M("#") + " are comments."],
      [M("out"), "Name of the outputs, without extension."],
      [M("--offset d"), "Distance (m) of the measures on each side of the trace (default two cells)."],
      [M("--tectonics"), "Throw from TECTONICS, all vertical movement, instead of FAULT_THROW."],
      [M("--no-figure"), "Write the tables only."]])

H2("How it works")
P("The trace is followed every cell side. At each point the displacement is read at the given offset on "
  "both sides, across the trace: from the sum of FAULT_THROW over the steps, or from TECTONICS. The side that "
  "went down more over the run is the down side (hanging wall). Then, for every step:")
EQ("throw = displacement of the up side − displacement of the down side")
EQ("throw rate = change of the throw in the step / step duration")
EQ("expansion index = layer thickness on the down side / on the up side")
P("The layer thickness is that of the layer at the end of the run. The expansion index is left out where "
  "the up side has less than 0.01 m of the layer; where the footwall is nearly bare, the mean thicknesses "
  "on both sides are the better measure.")

H2("Output files")
P(M("out_summary.csv") + " has one row per fault and step: time, trace length, maximum and mean throw, "
  "maximum and mean throw rate, mean layer thickness on the down and up sides, and the expansion index. "
  + M("out_profiles.csv") + " has the same measures for every point along each trace.")

# ======================================================================
CHAP("structure")
P("structure measures the structure of a result along a west-east row: how much each horizon is folded, "
  "which thrust slipped when, how much was eroded, and how much sediment lies buried under thrust "
  "sheets.", lead)
GLANCE([("Command", M("python3 -m sedarchpostpro structure model.grid out [options]")),
        ("Reads", "A SedArch result; best one with faults, " + M("[structure] fold_layers") + ", " +
                  M("stack_thrusts") + " and " + M("[maps] erosion = true") + "."),
        ("Writes", M("out.png") + " (figure), " + M("out_horizons.csv") + " (each horizon), " +
         M("out_row.csv") + " (each node of the row) and " + M("out_throw.csv") + " (each step).")])
FIGURE("structure.png", "structure on the thrust stack, row y = 5 km: the horizons every step, folded over "
       "the thrusts; the exhumation and the sediment buried under the thrust sheets along the row; and the "
       "fault throw of every step, which shows the thrusts slip in turn.", w=5.0)

H2("Command line")
ARGS([[M("model.grid"), "The SedArch result."],
      [M("out"), "Name of the outputs, without extension."],
      [M("--row y"), "The row, y in m from the grid origin (default the middle row)."],
      [M("--x x0 x1"), "The part of the row (m) over which the horizon dips are measured (default the "
                       "whole row)."],
      [M("--no-figure"), "Write the tables only."]])

H2("How it works")
P("For every horizon (the surface of each step, as it is at the end of the run) the dip between "
  "neighbouring nodes of the row is computed:")
EQ("dip = arctan( |z<sub>i+1</sub> − z<sub>i</sub>| / CELLSIDE )")
P("The largest dip is that of the forelimb of a fold; the width is the length of the row over which the dip "
  "is more than half of it, the relief the height range of the horizon. With " + M("fold_layers") +
  " the older horizons fold more than the growth strata above them, so the dip grows downwards. "
  "HORIZON_SHIFT gives how far each horizon moved apart from the surface.")
P("FAULT_THROW of each step shows where the faults moved in that step; the node of the row with the largest "
  "throw tells which thrust of a sequence slipped. EXHUMATION is the thickness eroded since the start of the "
  "run, FAULT_BURIED the sediment buried under thrust sheets at each node (" + M("stack_thrusts") +
  "). Maps the result does not hold are left out of the figure and written as empty fields.")

H2("Output files")
P(M("out_horizons.csv") + " has one row per horizon: step, time, the largest dip, its x, the width, the "
  "relief and the largest HORIZON_SHIFT. " + M("out_row.csv") + " has one row per node: x, y, the final "
  "elevation, EXHUMATION and FAULT_BURIED. " + M("out_throw.csv") + " has one row per step: time, the x of "
  "the largest throw along the row and that throw.")
P("The 3D viewer colours a model by these maps too: choose EROSION, EXHUMATION or FAULT_BURIED as the "
  "colour property.")

# ======================================================================
CHAP("Reference", appendix="")
H2("Commands")
P("All commands start with " + M("python3 -m sedarchpostpro") + ". Square brackets mark optional arguments. "
  "Every model file may be " + M(".grid") + " or " + M(".gridb") + ".")
TABLE([["Tool", "Arguments"],
       ["fitdepth", "model.grid params1.toml [params2.toml] result.grid"],
       ["rockprops", "model.grid parameters.toml result.grid"],
       ["wells", "model.grid wells.toml result.xyz"],
       ["crop", "model.grid result.grid [xmin xmax ymin ymax [zmin zmax]]"],
       ["avgmaps", "model.grid result.grid [m n]"],
       ["regrid", "model.grid parameters.toml result.gslib"],
       ["modelexport", "model.grid out.pvd [out.vts out.nc ...] [--every n]"],
       ["gpmexport", "model.grid result.hdf5"],
       ["mcstats", "stats.grid run1.grid [run2.grid ...]"],
       ["wheeler", "model.grid out [x0 y0 x1 y1] [--min-thickness t] [--smooth n] [--no-figure]"],
       ["sedfault", "model.grid traces.toml|traces.txt out [--offset d] [--tectonics] [--no-figure]"],
       ["structure", "model.grid out [--row y] [--x x0 x1] [--no-figure]"]],
      [1.2, 5.2], mono=(0, 1))

H2("Parameter-file keys")
TABLE([["Key", "Tool", "Meaning"],
       ["present_base", "fitdepth", "Present-day base of the model (map)."],
       ["present_top", "fitdepth", "Present-day top of the model (map)."],
       ["present_isopach", "fitdepth", "Present-day thickness of the model (map)."],
       ["overburden_top", "fitdepth", "Elevation of a flat overburden top."],
       ["overburden_thickness", "fitdepth", "Thickness of overburden above the model."],
       ["[[sediment]]", "rockprops", "One table per sediment type, in SED1, SED2, … order."],
       ["porosity_0, porosity_1000", "rockprops", "Porosity at 0 and 1000 m burial."],
       ["perm_0, perm_1000", "rockprops", "Horizontal permeability (mD) at 0 and 1000 m."],
       ["perm_ratio", "rockprops", "Horizontal / vertical permeability (default 1)."],
       ["wells", "{wells}", "Well coordinates: [[X, Y], …]."],
       ["property", "regrid", "Property to resample."],
       ["multiplicity", "regrid", "Refinement of the node spacing (default 1)."],
       ["horizontalize", "regrid", "Flatten the basement (true) or not (false, the default)."],
       ["cell_thickness", "regrid", "Output cell thickness (m)."],
       ["empty_value", "regrid", "Value above the model (default −999)."],
       ["headers", "regrid", "\"plain\", \"grid\" (default) or \"gslib\"."],
       ["include", "all", "Other parameter files whose keys are used where not set."]],
      [2.0, 0.95, 3.45])
H2("Properties added to models")
TABLE([["Keyword", "Tool", "Meaning"],
       ["THICKNESS", "rockprops", "Preserved thickness of the layer."],
       ["DEPO_LEVEL", "rockprops", "Water depth at deposition (positive below sea level)."],
       ["BURIAL", "rockprops", "Sediment thickness above the middle of the layer."],
       ["POR", "rockprops", "Porosity (fraction)."],
       ["PERMH, PERMV", "rockprops", "Horizontal and vertical permeability (mD)."],
       ["THICKNESS", "avgmaps", "Thickness of the averaged interval."],
       ["NAME_AVG", "avgmaps", "Thickness-weighted average of map NAME."],
       ["NAME_STDV", "mcstats", "Standard deviation of NAME (a factor for PERMH, PERMV)."],
       ["N_REALIZATIONS", "mcstats", "Number of runs combined."]],
      [1.75, 0.95, 3.7])

# ======================================================================
def cover_page(canv, doc):
    canv.saveState()
    canv.setFillColor(ACCENT)
    canv.rect(0, letter[1] - 0.32 * inch, letter[0], 0.32 * inch, stroke=0, fill=1)
    canv.restoreState()


def body_page(canv, doc):
    canv.saveState()
    w, h = letter
    canv.setStrokeColor(RULE)
    canv.setLineWidth(0.5)
    canv.line(doc.leftMargin, h - 0.62 * inch, w - doc.rightMargin, h - 0.62 * inch)
    canv.setFont("Sans-Demi", 7.8)
    canv.setFillColor(ACCENT)
    canv.drawString(doc.leftMargin, h - 0.55 * inch, "SEDARCHPOSTPRO USER GUIDE")
    canv.setFont("Sans", 7.8)
    canv.setFillColor(MUTED)
    canv.drawRightString(w - doc.rightMargin, h - 0.55 * inch, Doc.chapter_title)
    canv.setFont("Sans-Medium", 8.5)
    canv.setFillColor(INK)
    canv.drawRightString(w - doc.rightMargin, 0.55 * inch, str(doc.page))
    canv.restoreState()


doc = Doc(OUT, pagesize=letter, leftMargin=1.05 * inch, rightMargin=1.05 * inch,
          topMargin=0.95 * inch, bottomMargin=0.9 * inch,
          title="SedArchPostPro User Guide", author="SedArchPostPro",
          subject="4D viewer and post-processing tools for SedArch models")
frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f", leftPadding=0, rightPadding=0)
doc.addPageTemplates([PageTemplate(id="cover", frames=[frame], onPage=cover_page),
                      PageTemplate(id="body", frames=[frame], onPageEnd=body_page)])
doc.multiBuild(S)
print("written", os.path.abspath(OUT))
