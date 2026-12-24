"""
gl_view.py  –  PySide6 + OpenGL 4D geological viewer.

Renders stratigraphic surfaces (BATHYMETRY / SURFACE_<time> grids) with GPU-accelerated
vertex/fragment shaders.  Supports:
  • Full 3-D orbit / zoom / pan (mouse)
  • All timestep layers stacked (stratigraphic column)
  • Sediment lithology colour blending per vertex
  • Animated sea-level plane
  • Wireframe overlay toggle
"""

from __future__ import annotations

import math
import numpy as np

from PySide6.QtOpenGLWidgets import QOpenGLWidget
from PySide6.QtCore import Qt, QPoint, QPointF, QRectF, Signal
from PySide6.QtGui import (
    QMouseEvent, QWheelEvent,
    QPainter, QColor, QPen, QBrush, QFont, QPolygonF, QImage,
)

from OpenGL.GL import (
    GL_ARRAY_BUFFER, GL_COLOR_BUFFER_BIT, GL_CULL_FACE,
    GL_DEPTH_BUFFER_BIT, GL_DEPTH_TEST, GL_ELEMENT_ARRAY_BUFFER,
    GL_FALSE, GL_FILL, GL_FLOAT, GL_FRAGMENT_SHADER,
    GL_FRONT_AND_BACK, GL_LESS, GL_LINE, GL_LINES,
    GL_STATIC_DRAW, GL_TRIANGLES, GL_UNSIGNED_INT,
    GL_VERTEX_SHADER, GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA,
    GL_BLEND, GL_LEQUAL,
    glAttachShader, glBindBuffer, glBindVertexArray,
    glBlendFunc, glBufferData, glClear, glClearColor,
    glCompileShader, glCreateProgram, glCreateShader,
    glDeleteBuffers, glDeleteVertexArrays, glDepthFunc,
    glDrawElements, glEnable, glEnableVertexAttribArray,
    glGenBuffers, glGenVertexArrays, glGetUniformLocation,
    glLinkProgram, glPolygonMode, glShaderSource,
    glUniform1f, glUniform3f, glUniform4f, glUniformMatrix4fv,
    glUseProgram, glVertexAttribPointer, glViewport,
    glDisable, glLineWidth, glDrawArrays, glScissor,
    GL_SCISSOR_TEST,
)
from OpenGL.GL import glDeleteShader, glGetShaderiv, glGetShaderInfoLog
from OpenGL.GL import GL_COMPILE_STATUS, GL_LINK_STATUS, glGetProgramiv, glGetProgramInfoLog

from ..model.data_model import GridModel, SED_COLORS
from . import colouring
from .north_arrow import draw_north_arrow
from .colouring import ColorSpec


# ── GLSL shaders ──────────────────────────────────────────────────────────────

_VERT_SRC = """
#version 330 core

layout(location = 0) in vec3 aPos;
layout(location = 1) in vec3 aColor;
layout(location = 2) in vec3 aNormal;

out vec3 vColor;
out vec3 vNormal;

uniform mat4 uMVP;
uniform float uVExag;   // vertical exaggeration

void main() {
    vec3 pos = vec3(aPos.x, aPos.y, aPos.z * uVExag);
    gl_Position = uMVP * vec4(pos, 1.0);
    vColor  = aColor;
    vNormal = aNormal;
}
"""

_FRAG_SRC = """
#version 330 core

in vec3 vColor;
in vec3 vNormal;

out vec4 FragColor;

uniform float uAlpha;
uniform bool  uWireframe;
uniform vec3  uLightDir;   // normalised world-space direction toward light

void main() {
    if (uWireframe) {
        FragColor = vec4(0.15, 0.15, 0.15, uAlpha);
        return;
    }
    vec3 n    = normalize(vNormal);
    float diff = max(dot(n, normalize(uLightDir)), 0.0);
    // Two-sided: also light from below to avoid fully black undersides
    float diff2 = max(dot(-n, normalize(uLightDir)), 0.0) * 0.25;
    // Scaled so a level surface keeps its colour exactly (as in the
    // sections and the colour bar); slopes turned to / from the light
    // are a little brighter / darker.
    float level = max(normalize(uLightDir).z, 0.05);
    float light = 0.55 + 0.45 * diff / level + diff2;
    FragColor = vec4(vColor * clamp(light, 0.0, 1.12), uAlpha);
}
"""

_SEA_VERT = """
#version 330 core
layout(location = 0) in vec3 aPos;
uniform mat4  uMVP;
uniform float uVExag;
void main() {
    vec3 pos = vec3(aPos.x, aPos.y, aPos.z * uVExag);
    gl_Position = uMVP * vec4(pos, 1.0);
}
"""

_SEA_FRAG = """
#version 330 core
out vec4 FragColor;
uniform vec4 uColor;
void main() { FragColor = uColor; }
"""

_COMP_VERT = """
#version 330 core
layout(location = 0) in vec3 aPos;
layout(location = 1) in vec3 aColor;
out vec3 vColor;
uniform mat4 uMVP;
void main() {
    gl_Position = uMVP * vec4(aPos, 1.0);
    vColor = aColor;
}
"""

_COMP_FRAG = """
#version 330 core
in vec3 vColor;
out vec4 FragColor;
void main() { FragColor = vec4(vColor, 1.0); }
"""

_GRID_VERT = """
#version 330 core
layout(location = 0) in vec3 aPos;
layout(location = 1) in vec3 aColor;
out vec3 vColor;
uniform mat4  uMVP;
uniform float uVExag;
void main() {
    vec3 p      = vec3(aPos.x, aPos.y, aPos.z * uVExag);
    gl_Position = uMVP * vec4(p, 1.0);
    // tiny depth bias so lines sit just above the surface
    gl_Position.z -= 0.0002 * gl_Position.w;
    vColor = aColor;
}
"""

_GRID_FRAG = """
#version 330 core
in  vec3 vColor;
out vec4 FragColor;
uniform float uAlpha;
void main() { FragColor = vec4(vColor, uAlpha); }
"""


# ── Grid line geometry builder ────────────────────────────────────────────────

def _build_grid_lines(
    top: np.ndarray,
    cell_side: float,
    color: tuple = (1.0, 1.0, 1.0),
    spacing: int = 0,          # 0 = auto
) -> np.ndarray:
    """Return flat float32 array [x,y,z,r,g,b,...] for GL_LINES grid on terrain."""
    ny, nx = top.shape
    top_f  = top.astype(np.float32)
    r, g, b = color

    if spacing <= 0:
        spacing = max(1, min(nx, ny) // 10)   # ~10 lines per axis

    col_x = np.arange(nx, dtype=np.float32) * cell_side
    row_y = np.arange(ny, dtype=np.float32) * cell_side

    row_sel = np.arange(0, ny, spacing)
    col_sel = np.arange(0, nx, spacing)

    def _make_segs(p0_arr, p1_arr, z0_arr, z1_arr, fixed_arr, axis):
        """axis=0: fixed=Y; axis=1: fixed=X"""
        n_lines, n_segs = z0_arr.shape
        c = np.empty((n_lines, n_segs, 3), dtype=np.float32)
        c[:] = [r, g, b]
        if axis == 0:   # fixed Y, vary X
            v0 = np.stack([p0_arr,    fixed_arr, z0_arr, c[...,0], c[...,1], c[...,2]], axis=-1)
            v1 = np.stack([p1_arr,    fixed_arr, z1_arr, c[...,0], c[...,1], c[...,2]], axis=-1)
        else:           # fixed X, vary Y
            v0 = np.stack([fixed_arr, p0_arr,    z0_arr, c[...,0], c[...,1], c[...,2]], axis=-1)
            v1 = np.stack([fixed_arr, p1_arr,    z1_arr, c[...,0], c[...,1], c[...,2]], axis=-1)
        return np.stack([v0, v1], axis=2).reshape(-1, 6)

    parts = []

    # ── Along-X lines (constant Y row) ───────────────────────────────────
    if nx >= 2 and len(row_sel):
        nr   = len(row_sel)
        x0   = np.tile(col_x[:-1], (nr, 1))            # (nr, nx-1)
        x1   = np.tile(col_x[1:],  (nr, 1))
        yfix = np.tile(row_y[row_sel, None], (1, nx-1)) # (nr, nx-1)
        z0   = top_f[row_sel, :-1]
        z1   = top_f[row_sel, 1:]
        parts.append(_make_segs(x0, x1, z0, z1, yfix, axis=0))

    # ── Along-Y lines (constant X column) ────────────────────────────────
    if ny >= 2 and len(col_sel):
        nc   = len(col_sel)
        y0   = np.tile(row_y[:-1], (nc, 1))            # (nc, ny-1)
        y1   = np.tile(row_y[1:],  (nc, 1))
        xfix = np.tile(col_x[col_sel, None], (1, ny-1)) # (nc, ny-1)
        z0   = top_f[:-1, col_sel].T
        z1   = top_f[1:,  col_sel].T
        parts.append(_make_segs(y0, y1, z0, z1, xfix, axis=1))

    if not parts:
        return np.zeros(0, dtype=np.float32)
    return np.concatenate(parts).reshape(-1).astype(np.float32)


def _build_strati_lines(
    top: np.ndarray,
    cell_side: float,
    color: tuple = (0.0, 0.0, 0.0),
) -> np.ndarray:
    """Return flat float32 [x,y,z,r,g,b,...] for GL_LINES perimeter of a surface."""
    ny, nx = top.shape   # ny_nodes, nx_nodes
    top_f = top.astype(np.float32)
    r, g, b = color

    col_x = np.arange(nx, dtype=np.float32) * cell_side
    row_y = np.arange(ny, dtype=np.float32) * cell_side
    col   = np.array([r, g, b], dtype=np.float32)

    def _segs(x0, y0, z0, x1, y1, z1):
        n = len(x0)
        c = np.tile(col, (n, 1))
        v0 = np.stack([x0, y0, z0, c[:, 0], c[:, 1], c[:, 2]], axis=1)
        v1 = np.stack([x1, y1, z1, c[:, 0], c[:, 1], c[:, 2]], axis=1)
        return np.stack([v0, v1], axis=1).reshape(-1, 6)

    parts = [
        # Bottom edge (row 0) — along X
        _segs(col_x[:-1], np.full(nx - 1, row_y[0]),  top_f[0,  :-1],
              col_x[1:],  np.full(nx - 1, row_y[0]),  top_f[0,  1:]),
        # Top edge (last row) — along X
        _segs(col_x[:-1], np.full(nx - 1, row_y[-1]), top_f[-1, :-1],
              col_x[1:],  np.full(nx - 1, row_y[-1]), top_f[-1, 1:]),
        # Left edge (col 0) — along Y
        _segs(np.full(ny - 1, col_x[0]),  row_y[:-1], top_f[:-1, 0],
              np.full(ny - 1, col_x[0]),  row_y[1:],  top_f[1:,  0]),
        # Right edge (last col) — along Y
        _segs(np.full(ny - 1, col_x[-1]), row_y[:-1], top_f[:-1, -1],
              np.full(ny - 1, col_x[-1]), row_y[1:],  top_f[1:,  -1]),
    ]
    return np.concatenate(parts).reshape(-1).astype(np.float32)


def _build_bbox_lines(
    tx: float, ty: float, zmin: float, zmax: float,
    color: tuple = (0.8, 0.8, 0.3),
    x0: float = 0.0, y0: float = 0.0,
) -> np.ndarray:
    """Return flat float32 [x,y,z,r,g,b,...] for the 12 edges of the bounding box."""
    r, g, b = color
    # 8 corners: (x, y, z)
    corners = np.array([
        [x0, y0, zmin], [tx, y0, zmin], [tx, ty, zmin], [x0, ty, zmin],
        [x0, y0, zmax], [tx, y0, zmax], [tx, ty, zmax], [x0, ty, zmax],
    ], dtype=np.float32)
    # 12 edges as index pairs
    edges = [
        (0,1),(1,2),(2,3),(3,0),   # bottom face
        (4,5),(5,6),(6,7),(7,4),   # top face
        (0,4),(1,5),(2,6),(3,7),   # verticals
    ]
    verts = []
    col = [r, g, b]
    for a, b_idx in edges:
        verts.append([*corners[a], *col])
        verts.append([*corners[b_idx], *col])
    return np.array(verts, dtype=np.float32).reshape(-1)


# ── GPU line mesh (non-indexed, GL_LINES) ─────────────────────────────────────

class _LineMesh:
    __slots__ = ("vao", "vbo", "n_verts")

    def __init__(self):
        self.vao = self.vbo = self.n_verts = 0

    def upload(self, verts: np.ndarray):   # stride 6
        import ctypes
        self.vao = glGenVertexArrays(1)
        self.vbo = glGenBuffers(1)
        glBindVertexArray(self.vao)
        glBindBuffer(GL_ARRAY_BUFFER, self.vbo)
        glBufferData(GL_ARRAY_BUFFER, verts.nbytes, verts, GL_STATIC_DRAW)
        stride = 6 * 4
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, stride, None)
        glEnableVertexAttribArray(0)
        glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, stride, ctypes.c_void_p(12))
        glEnableVertexAttribArray(1)
        glBindVertexArray(0)
        self.n_verts = len(verts) // 6

    def draw(self):
        if self.n_verts == 0:
            return
        glBindVertexArray(self.vao)
        glDrawArrays(GL_LINES, 0, self.n_verts)
        glBindVertexArray(0)

    def free(self):
        if self.vao:
            glDeleteVertexArrays(1, [self.vao])
            glDeleteBuffers(1, [self.vbo])
            self.vao = self.vbo = 0


# Compass axis geometry: [x,y,z, r,g,b] × 6 vertices (3 axes × 2 endpoints)
_COMPASS_VERTS = np.array([
    0, 0, 0,   0.95, 0.25, 0.25,   # X origin  (red)
    1, 0, 0,   0.95, 0.25, 0.25,   # X tip
    0, 0, 0,   0.25, 0.90, 0.25,   # Y origin  (green)
    0, 1, 0,   0.25, 0.90, 0.25,   # Y tip
    0, 0, 0,   0.30, 0.55, 1.00,   # Z origin  (blue)
    0, 0, 1,   0.30, 0.55, 1.00,   # Z tip
], dtype=np.float32)


# ── Maths helpers ─────────────────────────────────────────────────────────────

def _perspective(fov_deg: float, aspect: float, near: float, far: float) -> np.ndarray:
    """Standard row-major projection matrix (column-vector convention)."""
    f = 1.0 / math.tan(math.radians(fov_deg) / 2.0)
    d = far - near
    return np.array([
        [f / aspect, 0,  0,                    0               ],
        [0,          f,  0,                    0               ],
        [0,          0, -(far + near) / d,    -2*far*near / d  ],
        [0,          0, -1,                    0               ],
    ], dtype=np.float32)


def _look_at(eye: np.ndarray, center: np.ndarray, up: np.ndarray) -> np.ndarray:
    """Standard row-major view matrix (column-vector convention)."""
    f = center - eye;  f = f / np.linalg.norm(f)
    s = np.cross(f, up); s = s / np.linalg.norm(s)
    u = np.cross(s, f)
    return np.array([
        [ s[0],  s[1],  s[2], -float(np.dot(s, eye))],
        [ u[0],  u[1],  u[2], -float(np.dot(u, eye))],
        [-f[0], -f[1], -f[2],  float(np.dot(f, eye))],
        [ 0,     0,     0,     1.0                   ],
    ], dtype=np.float32)


def _ortho_norm(v: np.ndarray) -> np.ndarray:
    n = np.linalg.norm(v)
    return v / n if n > 1e-12 else v


# ── Mesh builder ──────────────────────────────────────────────────────────────

def _build_surface_mesh(
    top: np.ndarray,
    seds: list[np.ndarray],
    cell_side: float,
    n_seds_global: int,
    sed_colors: list[tuple] | None = None,
    rgb: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (vertices float32, indices uint32) for a single surface.

    Vertex layout: [x, y, z, r, g, b]  (6 floats per vertex)
    Uses fully-vectorised numpy — no Python loops over grid cells.
    """
    ny_nodes, nx_nodes = top.shape   # nodes = cells + 1

    # ── XY coordinate grids ───────────────────────────────────────────────
    col_idx = np.arange(nx_nodes, dtype=np.float32) * cell_side
    row_idx = np.arange(ny_nodes, dtype=np.float32) * cell_side
    xx, yy = np.meshgrid(col_idx, row_idx)   # (ny, nx) each

    # ── Node colours: given (colour mode), else sediment colour blend ─────
    if rgb is not None:
        rgb = np.asarray(rgb, dtype=np.float32)
    elif seds:
        sed_arrays = [
            np.maximum(s.astype(np.float32), 0.0) if s is not None
            else np.zeros((ny_nodes, nx_nodes), dtype=np.float32)
            for s in seds
        ]
        fracs = np.stack(sed_arrays, axis=0)          # (n_seds, ny, nx)
        total = fracs.sum(axis=0, keepdims=True)
        total = np.where(total < 1e-9, 1.0, total)
        fracs /= total

        palette = sed_colors if sed_colors else SED_COLORS
        rgb = np.zeros((ny_nodes, nx_nodes, 3), dtype=np.float32)
        for i, frac in enumerate(fracs):
            sc = palette[i] if i < len(palette) else (0.5, 0.5, 0.5)
            rgb[:, :, 0] += frac * sc[0]
            rgb[:, :, 1] += frac * sc[1]
            rgb[:, :, 2] += frac * sc[2]
    else:
        rgb = np.full((ny_nodes, nx_nodes, 3), 0.6, dtype=np.float32)

    # ── Per-vertex normals via finite differences ─────────────────────────
    top_f = top.astype(np.float32)
    # Gradient gives dZ/dCol and dZ/dRow; divide by cell_side for world units
    dz_dc = np.gradient(top_f, axis=1) / cell_side   # dZ/dX
    dz_dr = np.gradient(top_f, axis=0) / cell_side   # dZ/dY
    # Normal = cross( (1,0,dz_dc), (0,1,dz_dr) ) = (-dz_dc, -dz_dr, 1)
    nx_n = -dz_dc
    ny_n = -dz_dr
    nz_n = np.ones_like(top_f)
    length = np.sqrt(nx_n**2 + ny_n**2 + nz_n**2)
    nx_n /= length;  ny_n /= length;  nz_n /= length

    # ── Pack vertex buffer [x, y, z, r, g, b, nx, ny, nz] ────────────────
    verts = np.empty((ny_nodes, nx_nodes, 9), dtype=np.float32)
    verts[:, :, 0] = xx
    verts[:, :, 1] = yy
    verts[:, :, 2] = top_f
    verts[:, :, 3:6] = rgb
    verts[:, :, 6] = nx_n
    verts[:, :, 7] = ny_n
    verts[:, :, 8] = nz_n

    # ── Triangle index buffer (2 tris per quad cell) ──────────────────────
    r = np.arange(ny_nodes - 1, dtype=np.uint32)
    c = np.arange(nx_nodes - 1, dtype=np.uint32)
    rr, cc = np.meshgrid(r, c, indexing='ij')   # (ny-1, nx-1)
    rr = rr.reshape(-1);  cc = cc.reshape(-1)

    i0 = rr * nx_nodes + cc
    i1 = i0 + 1
    i2 = (rr + 1) * nx_nodes + cc
    i3 = i2 + 1
    # Two triangles: (i0,i2,i1) and (i1,i2,i3)
    indices = np.stack([i0, i2, i1, i1, i2, i3], axis=1).reshape(-1).astype(np.uint32)

    return verts.reshape(-1), indices


def _build_sea_quad(
    x_min: float, x_max: float,
    y_min: float, y_max: float,
    z: float,
) -> tuple[np.ndarray, np.ndarray]:
    verts = np.array([
        x_min, y_min, z,
        x_max, y_min, z,
        x_max, y_max, z,
        x_min, y_max, z,
    ], dtype=np.float32)
    indices = np.array([0, 1, 2,  0, 2, 3], dtype=np.uint32)
    return verts, indices


# ── GPU mesh container ────────────────────────────────────────────────────────

class _GPUMesh:
    __slots__ = ("vao", "vbo", "ebo", "n_indices")

    def __init__(self):
        self.vao = self.vbo = self.ebo = 0
        self.n_indices = 0

    def upload(self, verts: np.ndarray, indices: np.ndarray, stride_floats: int = 9):
        import ctypes
        self.vao = glGenVertexArrays(1)
        self.vbo, self.ebo = glGenBuffers(2)
        glBindVertexArray(self.vao)

        glBindBuffer(GL_ARRAY_BUFFER, self.vbo)
        glBufferData(GL_ARRAY_BUFFER, verts.nbytes, verts, GL_STATIC_DRAW)

        glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, self.ebo)
        glBufferData(GL_ELEMENT_ARRAY_BUFFER, indices.nbytes, indices, GL_STATIC_DRAW)

        stride = stride_floats * 4
        # location 0: position  xyz   (offset  0)
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, stride, None)
        glEnableVertexAttribArray(0)
        if stride_floats >= 6:
            # location 1: colour  rgb   (offset 12)
            glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, stride, ctypes.c_void_p(12))
            glEnableVertexAttribArray(1)
        if stride_floats >= 9:
            # location 2: normal  xyz   (offset 24)
            glVertexAttribPointer(2, 3, GL_FLOAT, GL_FALSE, stride, ctypes.c_void_p(24))
            glEnableVertexAttribArray(2)

        glBindVertexArray(0)
        self.n_indices = len(indices)

    def draw(self):
        glBindVertexArray(self.vao)
        glDrawElements(GL_TRIANGLES, self.n_indices, GL_UNSIGNED_INT, None)
        glBindVertexArray(0)

    def free(self):
        if self.vao:
            glDeleteVertexArrays(1, [self.vao])
            glDeleteBuffers(2, [self.vbo, self.ebo])
            self.vao = self.vbo = self.ebo = 0


# ── Main OpenGL widget ────────────────────────────────────────────────────────

class GLView(QOpenGLWidget):
    """GPU-accelerated 4-D geological viewer."""

    sedColorsChanged = Signal(list)   # emitted when user picks a new sed colour

    def __init__(self, parent=None):
        super().__init__(parent)
        self._model: GridModel | None = None

        # GPU objects
        self._surface_meshes: list[_GPUMesh] = []   # one per timestep
        self._sea_mesh = _GPUMesh()
        self._prog = 0
        self._sea_prog = 0

        # Uniforms
        self._u_mvp = self._u_alpha = self._u_wire = 0
        self._u_light = self._u_vexag = 0
        self._u_sea_mvp = self._u_sea_color = 0

        # Grid lines
        self._grid_prog   = 0
        self._grid_meshes: list[_LineMesh] = []
        self._u_grid_mvp  = self._u_grid_vexag = self._u_grid_alpha = 0
        self.show_grid    = True

        # Strati lines (thin black surface perimeter boundaries)
        self._strati_meshes: list[_LineMesh] = []
        self.show_strati_lines = True

        # Bounding box (inner frame — node indices)
        self._bbox_mesh   = _LineMesh()
        self.show_bbox    = True

        # Extended frame (distance / depth labels)
        self._ext_bbox_mesh = _LineMesh()
        self.show_ext_bbox  = True

        # Compass
        self._comp_prog = 0
        self._comp_vao  = 0
        self._comp_vbo  = 0
        self._u_comp_mvp = 0

        # Vertical exaggeration (1 = true scale, >1 = stretched)
        self.v_exag = 2.0

        # Editable sediment palette — always 6 entries
        self._sed_colors: list[tuple] = list(SED_COLORS) + [
            (0.5, 0.5, 0.5)
        ] * max(0, 6 - len(SED_COLORS))
        # What the surfaces are coloured by (colouring.ColorSpec)
        self._color_spec: ColorSpec = ColorSpec()
        # Ternary corner assignment: indices into _sed_colors for top/BL/BR corners
        self._ternary_corners: list[int] = [0, 1, 2]
        self._ternary_corner_rects: list[QRectF] = []   # populated each paint
        self._ternary_pos: QPoint | None = None          # None = default bottom-right
        self._ternary_rect = QRectF()                    # full hit-test bounding rect
        self._ternary_dragging = False
        self._ternary_drag_offset = QPoint()

        # Sediment legend overlay (movable)
        self._legend_pos: QPoint | None = None
        self._legend_rect = QRectF()
        self._legend_box_rects: list[QRectF] = []
        self._legend_dragging = False
        self._legend_drag_offset = QPoint()

        # Compass overlay (movable)
        self._compass_center: QPoint | None = None
        self._compass_rect = QRectF()
        self._compass_dragging = False
        self._compass_drag_offset = QPoint()

        # Camera (spherical)
        self._azimuth   = 30.0    # degrees
        self._elevation = 25.0
        self._distance  = 3.0     # relative to scene size
        self._target    = np.array([0.0, 0.0, 0.0], dtype=np.float64)
        self._pan_speed = 1.0

        # Interaction
        self._last_mouse: QPoint | None = None
        self._mouse_btn: Qt.MouseButton | None = None

        # Visibility / render state
        self.show_sea_level  = True
        self.show_wireframe  = False
        self.layer_alpha     = 0.85   # surface transparency
        self.current_step    = 0      # which timestep to highlight / animate to
        self.show_all_layers = True   # draw all timestep surfaces stacked

        # Scene bounds (set when model loaded)
        self._cx = self._cy = self._cz = 0.0
        self._scene_radius = 1.0

        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

    # ── public API ────────────────────────────────────────────────────────────

    def set_model(self, model: GridModel):
        self._model = model
        self._color_spec = ColorSpec(colouring.default_mode(model))
        if self.isValid():
            self.makeCurrent()
            try:
                self._upload_model()
            except Exception as e:
                import traceback
                print("GL upload error:", e)
                traceback.print_exc()
            self.doneCurrent()
        self.update()

    def refresh_geometry(self):
        """The surfaces of the model changed (shown as elevation / depth /
        flat): build them again, keeping the colours and the view angle."""
        if self._model and self.isValid():
            dist = self._distance
            self.makeCurrent()
            self._upload_model()
            self.doneCurrent()
            self._distance = dist
        self.update()

    def set_color_spec(self, spec: ColorSpec):
        """Colour the surfaces by another property / colour map."""
        self._color_spec = spec.copy()
        if self._model and self.isValid():
            self.makeCurrent()
            self._upload_model()
            self.doneCurrent()
        self.update()

    def set_current_step(self, step: int):
        changed = step != self.current_step
        self.current_step = step
        if changed and self._model and self._model.moved:
            self.refresh_geometry()  # the earlier surfaces have moved too
        else:
            self.update()

    def set_show_all_layers(self, val: bool):
        self.show_all_layers = val
        self.update()

    def set_show_sea_level(self, val: bool):
        self.show_sea_level = val
        self.update()

    def set_wireframe(self, val: bool):
        self.show_wireframe = val
        self.update()

    def set_layer_alpha(self, alpha: float):
        self.layer_alpha = alpha
        self.update()

    def set_v_exag(self, val: float):
        self.v_exag = val
        self.update()

    def set_show_grid(self, val: bool):
        self.show_grid = val
        self.update()

    def set_show_bbox(self, val: bool):
        self.show_bbox = val
        self.update()

    def set_show_ext_bbox(self, val: bool):
        self.show_ext_bbox = val
        self.update()

    def set_show_strati_lines(self, val: bool):
        self.show_strati_lines = val
        self.update()

    def reset_camera(self):
        self._azimuth   = 30.0
        self._elevation = 25.0
        self._distance  = 3.0
        if self._model:
            tx, ty, zmin, zmax = self._model.get_extent()
            self._target = np.array([tx / 2, ty / 2, (zmin + zmax) / 2])
        self.update()

    # ── OpenGL lifecycle ──────────────────────────────────────────────────────

    def initializeGL(self):
        glEnable(GL_DEPTH_TEST)
        glDepthFunc(GL_LESS)
        glEnable(GL_BLEND)
        glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)
        glClearColor(0.96, 0.97, 0.98, 1.0)
        glLineWidth(1.0)

        self._prog     = self._compile_prog(_VERT_SRC, _FRAG_SRC)
        self._sea_prog = self._compile_prog(_SEA_VERT, _SEA_FRAG)

        self._u_mvp   = glGetUniformLocation(self._prog, "uMVP")
        self._u_alpha = glGetUniformLocation(self._prog, "uAlpha")
        self._u_wire  = glGetUniformLocation(self._prog, "uWireframe")
        self._u_light = glGetUniformLocation(self._prog, "uLightDir")
        self._u_vexag = glGetUniformLocation(self._prog, "uVExag")

        self._u_sea_mvp   = glGetUniformLocation(self._sea_prog, "uMVP")
        self._u_sea_color = glGetUniformLocation(self._sea_prog, "uColor")
        self._u_sea_vexag = glGetUniformLocation(self._sea_prog, "uVExag")

        # Grid lines
        self._grid_prog      = self._compile_prog(_GRID_VERT, _GRID_FRAG)
        self._u_grid_mvp     = glGetUniformLocation(self._grid_prog, "uMVP")
        self._u_grid_vexag   = glGetUniformLocation(self._grid_prog, "uVExag")
        self._u_grid_alpha   = glGetUniformLocation(self._grid_prog, "uAlpha")

        # Compass
        self._comp_prog  = self._compile_prog(_COMP_VERT, _COMP_FRAG)
        self._u_comp_mvp = glGetUniformLocation(self._comp_prog, "uMVP")
        self._setup_compass_vao()

        if self._model:
            self._upload_model()

    def resizeGL(self, w: int, h: int):
        glViewport(0, 0, w, h)
        if self._ternary_pos is not None:
            TW, TH = 150, int(150 * math.sqrt(3) / 2)
            self._ternary_pos = QPoint(
                max(0, min(self._ternary_pos.x(), w - TW - 10)),
                max(0, min(self._ternary_pos.y(), h - TH - 10)),
            )
        if self._legend_pos is not None:
            self._legend_pos = QPoint(
                max(0, min(self._legend_pos.x(), w - 180)),
                max(0, min(self._legend_pos.y(), h - 40)),
            )
        if self._compass_center is not None:
            S = 110
            self._compass_center = QPoint(
                max(S // 2 + 4, min(self._compass_center.x(), w - S // 2 - 4)),
                max(S // 2 + 20, min(self._compass_center.y(), h - S // 2 - 4)),
            )

    def paintGL(self):
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT)

        if not self._model or not self._surface_meshes:
            return

        mvp = self._compute_mvp()

        # ── surface layers ─────────────────────────────────────────────────
        glUseProgram(self._prog)
        glUniformMatrix4fv(self._u_mvp, 1, GL_FALSE, mvp.T.astype(np.float32))
        glUniform3f(self._u_light, 0.6, 0.5, 1.0)   # light from upper-right
        glUniform1f(self._u_vexag, self.v_exag)
        glUniform1f(self._u_wire, 0.0)

        n_meshes = len(self._surface_meshes)
        cur      = min(self.current_step, n_meshes - 1)

        # Which layers to draw: all up to current_step, or just current_step
        if self.show_all_layers:
            draw_range = range(cur + 1)
        else:
            draw_range = range(cur, cur + 1)

        for i in draw_range:
            mesh  = self._surface_meshes[i]
            alpha = self.layer_alpha if i == cur else self.layer_alpha * 0.55
            glUniform1f(self._u_alpha, alpha)
            glUniform1f(self._u_wire, 0.0)
            mesh.draw()
            if self.show_wireframe:
                glPolygonMode(GL_FRONT_AND_BACK, GL_LINE)
                glUniform1f(self._u_wire, 1.0)
                glUniform1f(self._u_alpha, 0.4)
                mesh.draw()
                glPolygonMode(GL_FRONT_AND_BACK, GL_FILL)

        # ── strati lines (thin black surface perimeter) ────────────────────
        if self.show_strati_lines and self._strati_meshes:
            glUseProgram(self._grid_prog)
            glUniformMatrix4fv(self._u_grid_mvp, 1, GL_FALSE, mvp.T.astype(np.float32))
            glUniform1f(self._u_grid_vexag, self.v_exag)
            glUniform1f(self._u_grid_alpha, 1.0)
            for i in draw_range:
                if i < len(self._strati_meshes):
                    self._strati_meshes[i].draw()
            glUseProgram(self._prog)

        # ── terrain-following grid lines ───────────────────────────────────
        if self.show_grid and self._grid_meshes:
            glUseProgram(self._grid_prog)
            glUniformMatrix4fv(self._u_grid_mvp, 1, GL_FALSE, mvp.T.astype(np.float32))
            glUniform1f(self._u_grid_vexag, self.v_exag)
            glUniform1f(self._u_grid_alpha, 0.12)
            if cur < len(self._grid_meshes):
                self._grid_meshes[cur].draw()
            glUseProgram(self._prog)   # restore surface program

        # ── inner frame + extended frame ───────────────────────────────────
        if (self.show_bbox or self.show_ext_bbox) and (self._bbox_mesh.n_verts or self._ext_bbox_mesh.n_verts):
            glUseProgram(self._grid_prog)
            glUniformMatrix4fv(self._u_grid_mvp, 1, GL_FALSE, mvp.T.astype(np.float32))
            glUniform1f(self._u_grid_vexag, self.v_exag)
            glUniform1f(self._u_grid_alpha, 0.9)
            if self.show_bbox and self._bbox_mesh.n_verts:
                self._bbox_mesh.draw()
            if self.show_ext_bbox and self._ext_bbox_mesh.n_verts:
                self._ext_bbox_mesh.draw()
            glUseProgram(self._prog)

        # ── sea level plane ────────────────────────────────────────────────
        if (self.show_sea_level and self._model.has_sea
                and self._sea_mesh.vao
                and self.current_step < len(self._model.time_steps)):
            sl = self._model.time_steps[self.current_step].sea_level
            # Rebuild sea mesh at current sea level (cheap, just 4 verts)
            tx, ty, _, _ = self._model.get_extent()
            sv, si = _build_sea_quad(0.0, tx, 0.0, ty, sl)
            glBindBuffer(GL_ARRAY_BUFFER, self._sea_mesh.vbo)
            glBufferData(GL_ARRAY_BUFFER, sv.nbytes, sv, GL_STATIC_DRAW)

            glDepthFunc(GL_LEQUAL)
            glUseProgram(self._sea_prog)
            glUniformMatrix4fv(self._u_sea_mvp, 1, GL_FALSE, mvp.T.astype(np.float32))
            glUniform4f(self._u_sea_color, 0.15, 0.45, 0.95, 0.12)
            glUniform1f(self._u_sea_vexag, self.v_exag)
            self._sea_mesh.draw()
            glDepthFunc(GL_LESS)

        # (compass drawn via QPainter in paintEvent)

    # ── 2-D overlays (QPainter) ───────────────────────────────────────────────

    def paintEvent(self, event):
        """Called by Qt; triggers OpenGL paintGL then draws 2-D overlays."""
        super().paintEvent(event)
        if not self._model:
            return
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        self._draw_compass(painter)
        self._draw_north(painter)
        if self._color_spec.is_lith:
            self._draw_legend(painter)
            self._draw_ternary(painter)
        else:
            self._draw_colorbar(painter)
            self._ternary_corner_rects = []
            self._ternary_rect = QRectF()
        if self.show_bbox:
            self._draw_bbox_labels(painter)
        if self.show_ext_bbox:
            self._draw_ext_bbox_labels(painter)
        painter.end()

    def _draw_bbox_labels(self, painter: QPainter):
        """Tick marks (every node/Z-step) + labels (every 10) on all 12 edges."""
        m = self._model
        tx, ty, zmin, zmax = m.get_extent()
        ve  = self.v_exag
        mvp = self._compute_mvp()
        W, H = max(self.width(), 1), max(self.height(), 1)

        def project(x, y, z):
            clip = mvp @ np.array([x, y, z * ve, 1.0], dtype=np.float64)
            if clip[3] <= 0:
                return None
            ndc = clip[:3] / clip[3]
            return ((ndc[0] + 1) * 0.5 * W,
                    (1 - (ndc[1] + 1) * 0.5) * H)

        box_ctr = project(tx / 2, ty / 2, (zmin + zmax) / 2)

        def edge_perp(pt_a, pt_b):
            if pt_a is None or pt_b is None or box_ctr is None:
                return (0.0, 4.0)
            dx = pt_b[0] - pt_a[0];  dy = pt_b[1] - pt_a[1]
            L  = math.sqrt(dx * dx + dy * dy) or 1.0
            p  = (-dy / L, dx / L)
            mid = ((pt_a[0] + pt_b[0]) / 2, (pt_a[1] + pt_b[1]) / 2)
            dot = p[0] * (mid[0] - box_ctr[0]) + p[1] * (mid[1] - box_ctr[1])
            return p if dot >= 0 else (-p[0], -p[1])

        TICK   = 4
        TICK_L = 7
        font_tick  = QFont("Arial", 7)
        font_label = QFont("Arial", 7, QFont.Weight.Bold)

        def draw_edge_x(y_fix, z_fix, color):
            """4 X-parallel edges (vary X, fix Y and Z)."""
            pt_a = project(0,  y_fix, z_fix)
            pt_b = project(tx, y_fix, z_fix)
            ox, oy = edge_perp(pt_a, pt_b)
            painter.setPen(QPen(color, 1))
            for i in range(m.nx + 1):
                pt = project(i * m.cell_side, y_fix, z_fix)
                if pt is None:
                    continue
                labelled = (i % 10 == 0)
                tl = TICK_L if labelled else TICK
                px, py = int(pt[0]), int(pt[1])
                painter.drawLine(px, py, int(px + ox * tl), int(py + oy * tl))
                if labelled:
                    painter.setFont(font_label)
                    lx = int(px + ox * (tl + 3))
                    ly = int(py + oy * (tl + 3))
                    painter.drawText(lx - 16, ly - 7, 32, 14,
                                     Qt.AlignmentFlag.AlignHCenter, str(i))

        def draw_edge_y(x_fix, z_fix, color):
            """4 Y-parallel edges (vary Y, fix X and Z)."""
            pt_a = project(x_fix, 0,  z_fix)
            pt_b = project(x_fix, ty, z_fix)
            ox, oy = edge_perp(pt_a, pt_b)
            painter.setPen(QPen(color, 1))
            for j in range(m.ny + 1):
                pt = project(x_fix, j * m.cell_side, z_fix)
                if pt is None:
                    continue
                labelled = (j % 10 == 0)
                tl = TICK_L if labelled else TICK
                px, py = int(pt[0]), int(pt[1])
                painter.drawLine(px, py, int(px + ox * tl), int(py + oy * tl))
                if labelled:
                    painter.setFont(font_label)
                    lx = int(px + ox * (tl + 3))
                    ly = int(py + oy * (tl + 3))
                    painter.drawText(lx - 16, ly - 7, 32, 14,
                                     Qt.AlignmentFlag.AlignHCenter, str(j))

        # Z tick step
        z_range = max(zmax - zmin, 1.0)
        raw    = z_range / 30
        mag    = 10 ** math.floor(math.log10(max(abs(raw), 1)))
        z_step = next((mag * f for f in (1, 2, 2.5, 5, 10) if mag * f >= raw), mag * 10)

        def draw_edge_z(x_fix, y_fix, color):
            """4 Z-parallel (vertical) edges (vary Z, fix X and Y)."""
            pt_a = project(x_fix, y_fix, zmin)
            pt_b = project(x_fix, y_fix, zmax)
            ox, oy = edge_perp(pt_a, pt_b)
            painter.setPen(QPen(color, 1))
            tick_i = 0
            z = math.ceil(zmin / z_step) * z_step
            while z <= zmax + 1e-6:
                pt = project(x_fix, y_fix, z)
                if pt is not None:
                    labelled = (tick_i % 10 == 0)
                    tl = TICK_L if labelled else TICK
                    px, py = int(pt[0]), int(pt[1])
                    painter.drawLine(px, py, int(px + ox * tl), int(py + oy * tl))
                    if labelled:
                        painter.setFont(font_tick)
                        lx = int(px + ox * (tl + 3))
                        ly = int(py + oy * (tl + 3))
                        painter.drawText(lx - 26, ly - 7, 24, 14,
                                         Qt.AlignmentFlag.AlignRight,
                                         f"{m.z_label(z):.0f}")
                z += z_step;  tick_i += 1

        col_x = QColor(255, 80,  80)
        col_y = QColor(80,  220, 80)
        col_z = QColor(80,  160, 255)

        # 4 X-parallel edges
        draw_edge_x(0,  zmin, col_x)
        draw_edge_x(ty, zmin, col_x)
        draw_edge_x(0,  zmax, col_x)
        draw_edge_x(ty, zmax, col_x)

        # 4 Y-parallel edges
        draw_edge_y(0,  zmin, col_y)
        draw_edge_y(tx, zmin, col_y)
        draw_edge_y(0,  zmax, col_y)
        draw_edge_y(tx, zmax, col_y)

        # 4 Z-parallel (vertical) edges
        draw_edge_z(0,  0,  col_z)
        draw_edge_z(tx, 0,  col_z)
        draw_edge_z(0,  ty, col_z)
        draw_edge_z(tx, ty, col_z)

    def _draw_ext_bbox_labels(self, painter: QPainter):
        """Distance (X/Y) and depth (Z) labels on all 12 edges of outer frame."""
        m = self._model
        tx, ty, zmin, zmax = m.get_extent()
        pad_x = tx * 0.20;  pad_y = ty * 0.20;  pad_z = (zmax - zmin) * 0.20
        # Outer frame world bounds
        ox0 = -pad_x;  ox1 = tx + pad_x
        oy0 = -pad_y;  oy1 = ty + pad_y
        oz0 = zmin - pad_z;  oz1 = zmax + pad_z
        ve  = self.v_exag
        mvp = self._compute_mvp()
        W, H = max(self.width(), 1), max(self.height(), 1)

        def project(x, y, z):
            clip = mvp @ np.array([x, y, z * ve, 1.0], dtype=np.float64)
            if clip[3] <= 0:
                return None
            ndc = clip[:3] / clip[3]
            return ((ndc[0] + 1) * 0.5 * W,
                    (1 - (ndc[1] + 1) * 0.5) * H)

        box_ctr = project((ox0 + ox1) / 2, (oy0 + oy1) / 2, (oz0 + oz1) / 2)

        def edge_perp(pt_a, pt_b):
            if pt_a is None or pt_b is None or box_ctr is None:
                return (0.0, 4.0)
            dx = pt_b[0] - pt_a[0];  dy = pt_b[1] - pt_a[1]
            L  = math.sqrt(dx * dx + dy * dy) or 1.0
            p  = (-dy / L, dx / L)
            mid = ((pt_a[0] + pt_b[0]) / 2, (pt_a[1] + pt_b[1]) / 2)
            dot = p[0] * (mid[0] - box_ctr[0]) + p[1] * (mid[1] - box_ctr[1])
            return p if dot >= 0 else (-p[0], -p[1])

        # Tick spacing: every 10 nodes for X/Y, auto-step for Z
        node_step = 10
        z_range   = max(zmax - zmin, 1.0)
        raw       = z_range / 10
        mag       = 10 ** math.floor(math.log10(max(abs(raw), 1)))
        z_step    = next((mag * f for f in (1, 2, 2.5, 5, 10) if mag * f >= raw), mag * 10)

        TICK_L = 10
        col    = QColor(40, 40, 50)
        font   = QFont("Arial", 7)
        painter.setFont(font)

        def dist_lbl(metres):
            return f"{metres/1000:.2f}km" if metres >= 1000 else f"{metres:.0f}m"

        def draw_edge_x(y_fix, z_fix):
            pt_a = project(ox0, y_fix, z_fix)
            pt_b = project(ox1, y_fix, z_fix)
            epx, epy = edge_perp(pt_a, pt_b)
            painter.setPen(QPen(col, 1))
            for i in range(0, m.nx + 1, node_step):
                d  = i * m.cell_side
                pt = project(d, y_fix, z_fix)
                if pt is None:
                    continue
                px, py = int(pt[0]), int(pt[1])
                painter.drawLine(px, py, int(px + epx * TICK_L), int(py + epy * TICK_L))
                lx = int(px + epx * (TICK_L + 3))
                ly = int(py + epy * (TICK_L + 3))
                painter.drawText(lx - 22, ly - 7, 44, 14,
                                 Qt.AlignmentFlag.AlignHCenter, dist_lbl(d))

        def draw_edge_y(x_fix, z_fix):
            pt_a = project(x_fix, oy0, z_fix)
            pt_b = project(x_fix, oy1, z_fix)
            epx, epy = edge_perp(pt_a, pt_b)
            painter.setPen(QPen(col, 1))
            for j in range(0, m.ny + 1, node_step):
                d  = j * m.cell_side
                pt = project(x_fix, d, z_fix)
                if pt is None:
                    continue
                px, py = int(pt[0]), int(pt[1])
                painter.drawLine(px, py, int(px + epx * TICK_L), int(py + epy * TICK_L))
                lx = int(px + epx * (TICK_L + 3))
                ly = int(py + epy * (TICK_L + 3))
                painter.drawText(lx - 22, ly - 7, 44, 14,
                                 Qt.AlignmentFlag.AlignHCenter, dist_lbl(d))

        def draw_edge_z(x_fix, y_fix):
            pt_a = project(x_fix, y_fix, oz0)
            pt_b = project(x_fix, y_fix, oz1)
            epx, epy = edge_perp(pt_a, pt_b)
            painter.setPen(QPen(col, 1))
            z = math.ceil(oz0 / z_step) * z_step
            while z <= oz1 + 1e-6:
                pt = project(x_fix, y_fix, z)
                if pt is not None:
                    px, py = int(pt[0]), int(pt[1])
                    painter.drawLine(px, py, int(px + epx * TICK_L), int(py + epy * TICK_L))
                    lx = int(px + epx * (TICK_L + 3))
                    ly = int(py + epy * (TICK_L + 3))
                    painter.drawText(lx - 28, ly - 7, 26, 14,
                                     Qt.AlignmentFlag.AlignRight,
                                     f"{m.z_label(z):.0f}m")
                z += z_step

        # 4 X-parallel edges
        draw_edge_x(oy0, oz0);  draw_edge_x(oy1, oz0)
        draw_edge_x(oy0, oz1);  draw_edge_x(oy1, oz1)
        # 4 Y-parallel edges
        draw_edge_y(ox0, oz0);  draw_edge_y(ox1, oz0)
        draw_edge_y(ox0, oz1);  draw_edge_y(ox1, oz1)
        # 4 Z-parallel vertical edges
        draw_edge_z(ox0, oy0);  draw_edge_z(ox1, oy0)
        draw_edge_z(ox0, oy1);  draw_edge_z(ox1, oy1)

    def _draw_north(self, painter: QPainter):
        """North arrow in the top-left corner, turning with the camera."""
        az = math.radians(self._azimuth)
        el = math.radians(self._elevation)
        eye_dir = np.array([math.cos(el) * math.sin(az),
                            math.cos(el) * math.cos(az), math.sin(el)])
        right = np.cross(-eye_dir, np.array([0., 0., 1.]))
        if np.linalg.norm(right) < 1e-9:
            right = np.array([1., 0., 0.])
        right /= np.linalg.norm(right)
        up = np.cross(right, -eye_dir)
        nx, ny = self._model.north_xy()
        north = np.array([nx, ny, 0.0])
        draw_north_arrow(painter, 36, 36, float(np.dot(north, right)),
                         -float(np.dot(north, up)))

    def _draw_compass(self, painter: QPainter):
        """Draw XYZ compass with thick colored arrows and matching labels."""
        S = 110;  M = 8

        # Default position: bottom-left (cx, cy = circle centre)
        if self._compass_center is None:
            self._compass_center = QPoint(M + S // 2,
                                          self.height() - M - S // 2)
        cx = self._compass_center.x()
        cy = self._compass_center.y()

        # ── hit-test rect (circle only) ───────────────────────────────────
        self._compass_rect = QRectF(cx - S // 2 - 2, cy - S // 2 - 2,
                                    S + 4, S + 4)

        # Background circle
        painter.setBrush(QBrush(QColor(240, 242, 245, 210)))
        painter.setPen(QPen(QColor(160, 160, 170), 1))
        painter.drawEllipse(QPointF(cx, cy), S // 2, S // 2)

        az = math.radians(self._azimuth)
        el = math.radians(self._elevation)
        R  = S * 0.36   # axis arm length in pixels

        # Build view basis vectors for 2-D projection
        eye_dir = np.array([
            math.cos(el) * math.sin(az),
            math.cos(el) * math.cos(az),
            math.sin(el),
        ])
        fwd = -eye_dir
        right = np.cross(fwd, np.array([0., 0., 1.]))
        if np.linalg.norm(right) < 1e-9:
            right = np.array([1., 0., 0.])
        right /= np.linalg.norm(right)
        up = np.cross(right, fwd)

        def _proj(v3):
            """Project 3-D unit vector onto compass 2-D plane."""
            px =  float(np.dot(v3, right)) * R
            py = -float(np.dot(v3, up))    * R
            return QPointF(cx + px, cy + py)

        origin = QPointF(cx, cy)

        axes = [
            (np.array([1., 0., 0.]), "X", QColor(230,  60,  60)),
            (np.array([0., 1., 0.]), "Y", QColor( 50, 200,  50)),
            (np.array([0., 0., 1.]), "Z", QColor( 60, 130, 255)),
        ]

        # Depth-sort: draw farthest axis first (back-to-front)
        depths = [float(np.dot(ax, eye_dir)) for ax, _, _ in axes]
        order  = sorted(range(3), key=lambda i: depths[i], reverse=True)

        ARROW_LEN  = 10   # arrowhead length in px
        ARROW_W    = 4    # arrowhead half-width in px
        LINE_W     = 3    # shaft thickness
        font = QFont("Arial", 9, QFont.Weight.Bold)
        painter.setFont(font)

        for i in order:
            ax, label, color = axes[i]
            tip = _proj(ax)

            dx = tip.x() - origin.x()
            dy = tip.y() - origin.y()
            length = math.hypot(dx, dy)

            # ── shaft (stop short of arrowhead base) ─────────────────────
            if length > 1e-3:
                ux, uy = dx / length, dy / length
                # shaft ends at arrowhead base
                base = QPointF(tip.x() - ux * ARROW_LEN,
                               tip.y() - uy * ARROW_LEN)
                pen = QPen(color, LINE_W, Qt.PenStyle.SolidLine,
                           Qt.PenCapStyle.RoundCap)
                painter.setPen(pen)
                painter.drawLine(origin, base)

                # ── filled arrowhead ──────────────────────────────────────
                px2, py2 = -uy, ux   # perpendicular
                poly = QPolygonF([
                    tip,
                    QPointF(base.x() + px2 * ARROW_W, base.y() + py2 * ARROW_W),
                    QPointF(base.x() - px2 * ARROW_W, base.y() - py2 * ARROW_W),
                ])
                painter.setBrush(QBrush(color))
                painter.setPen(Qt.PenStyle.NoPen)
                painter.drawPolygon(poly)

            # ── axis label just beyond the tip ────────────────────────────
            label_pt = _proj(ax * 1.38)
            painter.setPen(color)
            painter.drawText(
                QRectF(label_pt.x() - 10, label_pt.y() - 9, 20, 18),
                Qt.AlignmentFlag.AlignCenter, label,
            )

    # ── Sediment legend (movable overlay) ─────────────────────────────────────

    def _draw_legend(self, painter: QPainter):
        m = self._model
        n_seds = (min(len(m.sed_diameters), 6) if m and m.sed_diameters else
                  len(self._sed_colors))
        BOX = 14;  ROW = 22;  PAD = 10
        title_h = 22
        w_panel = 175
        h_panel = title_h + n_seds * ROW + PAD

        # Default position: top-right
        if self._legend_pos is None:
            self._legend_pos = QPoint(self.width() - w_panel - 10, 10)
        x0 = self._legend_pos.x()
        y0 = self._legend_pos.y()

        # ── panel background ──────────────────────────────────────────────
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QBrush(QColor(240, 242, 245, 220)))
        painter.drawRoundedRect(QRectF(x0, y0, w_panel, h_panel), 6, 6)

        # ── title ─────────────────────────────────────────────────────────
        font_b = QFont("Arial", 9, QFont.Weight.Bold)
        painter.setFont(font_b)
        painter.setPen(QColor(20, 20, 30))
        painter.drawText(QRectF(x0 + PAD, y0 + 2, w_panel, title_h),
                         Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                         "Sediments")

        # ── sediment rows ─────────────────────────────────────────────────
        font_n = QFont("Arial", 8)
        painter.setFont(font_n)
        self._legend_box_rects = []

        for i in range(n_seds):
            ry = y0 + title_h + i * ROW + 3
            sc = self._sed_colors[i]
            box_rect = QRectF(x0 + PAD, ry + 2, BOX, BOX)
            self._legend_box_rects.append(box_rect)

            painter.setBrush(QBrush(QColor(int(sc[0]*255), int(sc[1]*255), int(sc[2]*255))))
            painter.setPen(QPen(QColor(100, 100, 110), 1))
            painter.drawRect(box_rect)

            painter.setPen(QColor(20, 20, 30))
            diam = (m.sed_diameters[i] if m and i < len(m.sed_diameters) else None)
            label = f"SED{i+1}" + (f"  {diam:g} mm" if diam else "")
            painter.drawText(QRectF(x0 + PAD + BOX + 7, ry, w_panel, ROW),
                             Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                             label)

        # ── hit-test bounding rect ────────────────────────────────────────
        self._legend_rect = QRectF(x0, y0, w_panel, h_panel)

    def _draw_colorbar(self, painter: QPainter):
        """Colour bar of the colour mode (in the legend's place, movable)."""
        m = self._model
        spec = self._color_spec
        lo, hi = colouring.spec_range(m, spec)
        PAD, BAR_W, BAR_H, title_h = 10, 18, 160, 22
        w_panel, h_panel = 175, title_h + BAR_H + 2 * PAD
        if self._legend_pos is None:
            self._legend_pos = QPoint(self.width() - w_panel - 10, 10)
        x0, y0 = self._legend_pos.x(), self._legend_pos.y()

        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QBrush(QColor(240, 242, 245, 220)))
        painter.drawRoundedRect(QRectF(x0, y0, w_panel, h_panel), 6, 6)

        painter.setFont(QFont("Arial", 9, QFont.Weight.Bold))
        painter.setPen(QColor(20, 20, 30))
        painter.drawText(QRectF(x0 + PAD, y0 + 2, w_panel - 2 * PAD, title_h),
                         Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                         painter.fontMetrics().elidedText(
                             colouring.mode_label(m, spec.mode),
                             Qt.TextElideMode.ElideRight, w_panel - 2 * PAD))

        # Gradient, high values at the top
        t = np.linspace(1.0, 0.0, BAR_H)
        rgb = colouring.cmap_rgb(t, spec.cmap, spec.reverse)
        img = np.empty((BAR_H, BAR_W, 4), dtype=np.uint8)
        img[..., :3] = (rgb[:, None, :] * 255).astype(np.uint8)
        img[..., 3] = 255
        bx, by = x0 + PAD, y0 + title_h + PAD / 2
        qimg = QImage(img.tobytes(), BAR_W, BAR_H, BAR_W * 4,
                      QImage.Format.Format_RGBA8888)
        painter.drawImage(int(bx), int(by), qimg)
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.setPen(QPen(QColor(100, 100, 110), 1))
        painter.drawRect(QRectF(bx, by, BAR_W, BAR_H))

        painter.setFont(QFont("Arial", 8))
        painter.setPen(QColor(20, 20, 30))
        for k in range(5):
            f = k / 4
            yy = by + BAR_H * (1 - f)
            v = lo + f * (hi - lo)
            painter.drawLine(QPointF(bx + BAR_W, yy), QPointF(bx + BAR_W + 4, yy))
            painter.drawText(QRectF(bx + BAR_W + 7, yy - 8, 110, 16),
                             Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                             f"{v:.4g}")
        self._legend_box_rects = []
        self._legend_rect = QRectF(x0, y0, w_panel, h_panel)

    def _draw_ternary(self, painter: QPainter):
        """Triangular ternary: three selectable corner end-members.
        Interior gradient = lithcolor blend of the 3 chosen sediments.
        Click a corner label to reassign which sediment goes there.
        """
        W   = 150
        H   = int(W * math.sqrt(3) / 2)   # equilateral height ≈ 130
        PAD = 14

        # Default position: bottom-right; preserved once set
        if self._ternary_pos is None:
            self._ternary_pos = QPoint(
                self.width()  - W - PAD - 10,
                self.height() - H - PAD - 28,
            )
        x0 = self._ternary_pos.x()
        y0 = self._ternary_pos.y()

        # Triangle vertex coords inside the W×H image
        v1x, v1y = W / 2,   0        # top
        v2x, v2y = 0,        H        # bottom-left
        v3x, v3y = W,        H        # bottom-right

        # ── Gradient image (vectorised numpy) ────────────────────────────
        px = np.arange(W, dtype=np.float32)
        py = np.arange(H, dtype=np.float32)
        PX, PY = np.meshgrid(px, py)

        denom = (v2y - v3y)*(v1x - v3x) + (v3x - v2x)*(v1y - v3y)
        b1 = ((v2y - v3y)*(PX - v3x) + (v3x - v2x)*(PY - v3y)) / denom
        b2 = ((v3y - v1y)*(PX - v3x) + (v1x - v3x)*(PY - v3y)) / denom
        b3 = 1.0 - b1 - b2

        inside = (b1 >= -0.005) & (b2 >= -0.005) & (b3 >= -0.005)
        b1c = np.clip(b1, 0.0, 1.0)
        b2c = np.clip(b2, 0.0, 1.0)
        b3c = np.clip(b3, 0.0, 1.0)

        # Colours from the three selected corner sediments
        c = [np.array(self._sed_colors[self._ternary_corners[i]], dtype=np.float32)
             for i in range(3)]
        rgb = b1c[..., None]*c[0] + b2c[..., None]*c[1] + b3c[..., None]*c[2]
        rgb = np.clip(rgb, 0.0, 1.0)

        alpha    = np.where(inside, 230, 0).astype(np.uint8)
        img_arr  = np.empty((H, W, 4), dtype=np.uint8)
        img_arr[..., :3] = (rgb * 255).astype(np.uint8)
        img_arr[..., 3]  = alpha

        raw  = img_arr.tobytes()
        qimg = QImage(raw, W, H, W * 4, QImage.Format.Format_RGBA8888)
        painter.drawImage(x0, y0, qimg)

        # ── Triangle border ───────────────────────────────────────────────
        tri = QPolygonF([
            QPointF(x0 + v1x, y0 + v1y),
            QPointF(x0 + v2x, y0 + v2y),
            QPointF(x0 + v3x, y0 + v3y),
        ])
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.setPen(QPen(QColor(80, 80, 90), 1))
        painter.drawPolygon(tri)

        # ── Corner labels (selectable — click to reassign) ────────────────
        font_b = QFont("Arial", 8, QFont.Weight.Bold)
        painter.setFont(font_b)

        LW, LH = 44, 16   # label rect size
        corner_defs = [
            (x0 + v1x - LW/2,  y0 + v1y - LH - 4,  Qt.AlignmentFlag.AlignHCenter),   # top
            (x0 + v2x - LW - 4, y0 + v2y - LH/2,    Qt.AlignmentFlag.AlignRight),     # BL
            (x0 + v3x + 4,      y0 + v3y - LH/2,    Qt.AlignmentFlag.AlignLeft),      # BR
        ]

        self._ternary_corner_rects = []
        for ci_pos, (lx, ly, align) in enumerate(corner_defs):
            sed_idx = self._ternary_corners[ci_pos]
            lbl = f"SED{sed_idx + 1}"
            sc  = self._sed_colors[sed_idx]
            rect = QRectF(lx, ly, LW, LH)
            self._ternary_corner_rects.append(rect)

            # Subtle highlight background to hint clickability
            painter.setBrush(QBrush(QColor(255, 255, 255, 120)))
            painter.setPen(QPen(QColor(160, 160, 170), 1))
            painter.drawRoundedRect(rect, 3, 3)

            painter.setPen(QColor(int(sc[0]*255), int(sc[1]*255), int(sc[2]*255)))
            painter.drawText(rect, align | Qt.AlignmentFlag.AlignVCenter, lbl)

        # ── Store overall hit-test bounding rect ──────────────────────────
        left   = x0 - LW - 8
        top    = y0 - LH - 6
        right  = x0 + W + LW + 8
        bottom = y0 + H + LH
        self._ternary_rect = QRectF(left, top, right - left, bottom - top)

    # ── GPU helpers ───────────────────────────────────────────────────────────

    def _compile_prog(self, vert_src: str, frag_src: str) -> int:
        def _shader(kind, src):
            sh = glCreateShader(kind)
            glShaderSource(sh, src)
            glCompileShader(sh)
            if not glGetShaderiv(sh, GL_COMPILE_STATUS):
                raise RuntimeError(glGetShaderInfoLog(sh).decode())
            return sh

        prog = glCreateProgram()
        vs = _shader(GL_VERTEX_SHADER,   vert_src)
        fs = _shader(GL_FRAGMENT_SHADER, frag_src)
        glAttachShader(prog, vs); glAttachShader(prog, fs)
        glLinkProgram(prog)
        glDeleteShader(vs); glDeleteShader(fs)
        if not glGetProgramiv(prog, GL_LINK_STATUS):
            raise RuntimeError(glGetProgramInfoLog(prog).decode())
        return prog

    def _setup_compass_vao(self):
        import ctypes
        self._comp_vao = glGenVertexArrays(1)
        self._comp_vbo = glGenBuffers(1)
        glBindVertexArray(self._comp_vao)
        glBindBuffer(GL_ARRAY_BUFFER, self._comp_vbo)
        glBufferData(GL_ARRAY_BUFFER, _COMPASS_VERTS.nbytes, _COMPASS_VERTS, GL_STATIC_DRAW)
        stride = 6 * 4
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, stride, None)
        glEnableVertexAttribArray(0)
        glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, stride, ctypes.c_void_p(12))
        glEnableVertexAttribArray(1)
        glBindVertexArray(0)

    def _draw_compass_gl(self):
        """Render XYZ axis lines in a small sub-viewport (bottom-left)."""
        S = 100   # compass viewport size in pixels
        margin = 8
        W, H = self.width(), self.height()

        glViewport(margin, margin, S, S)
        glEnable(GL_SCISSOR_TEST)
        glScissor(margin, margin, S, S)
        glClear(GL_DEPTH_BUFFER_BIT)

        # Rotation-only view (same azimuth/elevation, centred at origin)
        az = math.radians(self._azimuth)
        el = math.radians(self._elevation)
        eye = np.array([
            math.cos(el) * math.sin(az),
            math.cos(el) * math.cos(az),
            math.sin(el),
        ], dtype=np.float64) * 3.5
        view = _look_at(eye, np.zeros(3), np.array([0., 0., 1.]))
        # Orthographic-ish: just scale to fit axes in [-1,1] NDC
        scale = 0.65
        proj = np.array([
            [scale, 0, 0, 0],
            [0,     scale, 0, 0],
            [0,     0, scale, 0],
            [0,     0, 0,     1],
        ], dtype=np.float32)
        cmvp = proj @ view

        glDisable(GL_DEPTH_TEST)
        glUseProgram(self._comp_prog)
        glUniformMatrix4fv(self._u_comp_mvp, 1, GL_FALSE, cmvp.T.astype(np.float32))
        glBindVertexArray(self._comp_vao)
        glDrawArrays(GL_LINES, 0, 6)
        glBindVertexArray(0)
        glEnable(GL_DEPTH_TEST)

        glDisable(GL_SCISSOR_TEST)
        glViewport(0, 0, W, H)   # restore full viewport

    def _upload_model(self):
        m = self._model
        # Free old meshes
        for mesh in self._surface_meshes:
            mesh.free()
        self._surface_meshes.clear()
        for gm in self._grid_meshes:
            gm.free()
        self._grid_meshes.clear()
        for sm in self._strati_meshes:
            sm.free()
        self._strati_meshes.clear()
        self._sea_mesh.free()

        # Build one GPU mesh per timestep
        cur = max(0, min(self.current_step, m.nsteps - 1))
        now = m.horizons(cur) if m.moved else None
        for i, ts in enumerate(m.time_steps):
            if ts.top is None:
                continue
            top = ts.top if now is None or i > cur else now[i]
            rgb = colouring.node_rgb(m, i, self._color_spec, self._sed_colors)
            verts, indices = _build_surface_mesh(
                top, ts.seds, m.cell_side, m.nsed, self._sed_colors, rgb
            )
            gm = _GPUMesh()
            gm.upload(verts, indices)
            self._surface_meshes.append(gm)

            gl = _LineMesh()
            gl.upload(_build_grid_lines(top, m.cell_side))
            self._grid_meshes.append(gl)

            sl = _LineMesh()
            sl.upload(_build_strati_lines(top, m.cell_side, color=(0.55, 0.55, 0.55)))
            self._strati_meshes.append(sl)

        # Inner frame (yellow) + outer frame (white, 20% larger on all sides)
        tx, ty, zmin, zmax = m.get_extent()
        pad_x = tx * 0.20;  pad_y = ty * 0.20;  pad_z = (zmax - zmin) * 0.20
        self._bbox_mesh.upload(_build_bbox_lines(tx, ty, zmin, zmax,
                                                   color=(0.28, 0.28, 0.30)))
        self._ext_bbox_mesh.upload(_build_bbox_lines(
            tx + pad_x, ty + pad_y, zmin - pad_z, zmax + pad_z,
            color=(0.45, 0.45, 0.47),
            x0=-pad_x, y0=-pad_y,
        ))

        # Sea level mesh (placeholder geometry; z updated each frame)
        sl0 = m.time_steps[0].sea_level if m.time_steps else 0.0
        sv, si = _build_sea_quad(0.0, tx, 0.0, ty, sl0)
        self._sea_mesh.upload(sv, si, stride_floats=3)

        # Camera target = scene centre
        self._cx, self._cy = tx / 2, ty / 2
        self._cz = (zmin + zmax) / 2
        self._target = np.array([self._cx, self._cy, self._cz])
        self._scene_radius = math.sqrt(tx**2 + ty**2 + (zmax - zmin)**2) * 0.5 or 1.0
        self._distance = 2.5

    def _compute_mvp(self) -> np.ndarray:
        w, h = max(self.width(), 1), max(self.height(), 1)
        proj = _perspective(45.0, w / h, self._scene_radius * 0.001, self._scene_radius * 50)

        az  = math.radians(self._azimuth)
        el  = math.radians(self._elevation)
        r   = self._scene_radius * self._distance
        eye = self._target + np.array([
            r * math.cos(el) * math.sin(az),
            r * math.cos(el) * math.cos(az),
            r * math.sin(el),
        ])
        view = _look_at(eye, self._target, np.array([0.0, 0.0, 1.0]))
        return proj @ view

    # ── Mouse interaction ─────────────────────────────────────────────────────

    def mousePressEvent(self, event: QMouseEvent):
        if event.button() == Qt.MouseButton.LeftButton:
            pt = event.pos()

            # ── Legend: colour-box click or drag ─────────────────────────
            for i, rect in enumerate(self._legend_box_rects):
                if rect.contains(pt.x(), pt.y()):
                    self._pick_sed_color(i)
                    return
            if self._legend_rect.contains(pt.x(), pt.y()):
                self._legend_dragging = True
                lx = self._legend_pos.x() if self._legend_pos else 0
                ly = self._legend_pos.y() if self._legend_pos else 0
                self._legend_drag_offset = QPoint(pt.x() - lx, pt.y() - ly)
                self.setCursor(Qt.CursorShape.ClosedHandCursor)
                return

            # ── Compass drag ──────────────────────────────────────────────
            if self._compass_rect.contains(pt.x(), pt.y()):
                self._compass_dragging = True
                ccx = self._compass_center.x() if self._compass_center else 0
                ccy = self._compass_center.y() if self._compass_center else 0
                self._compass_drag_offset = QPoint(pt.x() - ccx, pt.y() - ccy)
                self.setCursor(Qt.CursorShape.ClosedHandCursor)
                return

            # ── Ternary: corner label click or drag ───────────────────────
            for ci, rect in enumerate(self._ternary_corner_rects):
                if rect.contains(pt.x(), pt.y()):
                    self._pick_ternary_corner(ci)
                    return
            if self._ternary_rect.contains(pt.x(), pt.y()):
                self._ternary_dragging = True
                tx = self._ternary_pos.x() if self._ternary_pos else 0
                ty = self._ternary_pos.y() if self._ternary_pos else 0
                self._ternary_drag_offset = QPoint(pt.x() - tx, pt.y() - ty)
                self.setCursor(Qt.CursorShape.ClosedHandCursor)
                return

        self._last_mouse = event.pos()
        self._mouse_btn  = event.button()

    def set_sed_colors(self, colors: list):
        """Apply an externally-changed sediment palette and re-render."""
        self._sed_colors = list(colors)
        if self._model and self.isValid():
            self.makeCurrent()
            self._upload_model()
            self.doneCurrent()
        self.update()

    def _pick_sed_color(self, idx: int):
        from PySide6.QtWidgets import QColorDialog
        sc = self._sed_colors[idx]
        initial = QColor(int(sc[0]*255), int(sc[1]*255), int(sc[2]*255))
        color = QColorDialog.getColor(initial, self, f"Choose colour for SED{idx+1}")
        if not color.isValid():
            return
        self._sed_colors[idx] = (color.redF(), color.greenF(), color.blueF())
        if self._model and self.isValid():
            self.makeCurrent()
            self._upload_model()
            self.doneCurrent()
        self.update()
        self.sedColorsChanged.emit(list(self._sed_colors))

    def _pick_ternary_corner(self, corner_pos: int):
        """Show a popup menu to reassign which sediment occupies a ternary corner."""
        from PySide6.QtWidgets import QMenu
        n_seds = len(self._model.sed_diameters) if self._model else 6
        n_seds = min(n_seds, 6)

        menu = QMenu(self)
        corner_names = ["Top", "Bottom-left", "Bottom-right"]
        menu.setTitle(f"{corner_names[corner_pos]} corner")

        actions = []
        for i in range(n_seds):
            sc = self._sed_colors[i]
            label = f"SED{i + 1}"
            if self._model and i < len(self._model.sed_diameters):
                label += f"  {self._model.sed_diameters[i]:g} mm"
            action = menu.addAction(label)
            # Mark currently assigned corner
            if self._ternary_corners[corner_pos] == i:
                action.setCheckable(True)
                action.setChecked(True)
            # Colour icon
            from PySide6.QtGui import QPixmap, QIcon
            px = QPixmap(14, 14)
            px.fill(QColor(int(sc[0]*255), int(sc[1]*255), int(sc[2]*255)))
            action.setIcon(QIcon(px))
            actions.append((action, i))

        chosen = menu.exec(self.mapToGlobal(
            self._ternary_corner_rects[corner_pos].center().toPoint()
        ))
        for action, i in actions:
            if action == chosen:
                self._ternary_corners[corner_pos] = i
                self.update()
                break

    def mouseReleaseEvent(self, event: QMouseEvent):
        if self._legend_dragging or self._compass_dragging or self._ternary_dragging:
            self._legend_dragging = False
            self._compass_dragging = False
            self._ternary_dragging = False
            self.setCursor(Qt.CursorShape.ArrowCursor)
            return
        self._last_mouse = None
        self._mouse_btn  = None

    def mouseMoveEvent(self, event: QMouseEvent):
        pos = event.pos()

        # ── Legend drag ───────────────────────────────────────────────────
        if self._legend_dragging:
            W = int(self._legend_rect.width()) if self._legend_rect else 175
            nx = pos.x() - self._legend_drag_offset.x()
            ny = pos.y() - self._legend_drag_offset.y()
            nx = max(0, min(nx, self.width()  - W - 4))
            ny = max(0, min(ny, self.height() - 40))
            self._legend_pos = QPoint(nx, ny)
            self.update()
            return

        # ── Compass drag ──────────────────────────────────────────────────
        if self._compass_dragging:
            S = 110
            nx = pos.x() - self._compass_drag_offset.x()
            ny = pos.y() - self._compass_drag_offset.y()
            nx = max(S // 2 + 4, min(nx, self.width()  - S // 2 - 4))
            ny = max(S // 2 + 20, min(ny, self.height() - S // 2 - 4))
            self._compass_center = QPoint(nx, ny)
            self.update()
            return

        # ── Ternary drag ──────────────────────────────────────────────────
        if self._ternary_dragging:
            TW, TH = 150, int(150 * math.sqrt(3) / 2)
            nx = pos.x() - self._ternary_drag_offset.x()
            ny = pos.y() - self._ternary_drag_offset.y()
            nx = max(0, min(nx, self.width()  - TW - 10))
            ny = max(0, min(ny, self.height() - TH - 10))
            self._ternary_pos = QPoint(nx, ny)
            self.update()
            return

        if self._last_mouse is None:
            return
        dx = event.pos().x() - self._last_mouse.x()
        dy = event.pos().y() - self._last_mouse.y()
        self._last_mouse = event.pos()

        if self._mouse_btn == Qt.MouseButton.LeftButton:
            # Orbit
            self._azimuth   += dx * 0.4
            self._elevation  = max(-89.0, min(89.0, self._elevation - dy * 0.4))
        elif self._mouse_btn == Qt.MouseButton.MiddleButton:
            # Pan
            scale = self._scene_radius * self._distance * 0.002
            az = math.radians(self._azimuth)
            right   = np.array([ math.cos(az), -math.sin(az), 0.0])
            up_world = np.array([0.0, 0.0, 1.0])
            self._target -= right    * dx * scale
            self._target += up_world * dy * scale
        elif self._mouse_btn == Qt.MouseButton.RightButton:
            # Zoom via right-drag (drag up = zoom in, drag down = zoom out)
            self._distance = max(0.3, self._distance * (1.0 - dy * 0.005))

        self.update()

    def wheelEvent(self, event: QWheelEvent):
        delta = event.angleDelta().y()
        self._distance = max(0.3, self._distance * (1.0 - delta / 1200.0))
        self.update()

    def keyPressEvent(self, event):
        key = event.key()
        if key == Qt.Key.Key_R:
            self.reset_camera()
        elif key == Qt.Key.Key_W:
            self.set_wireframe(not self.show_wireframe)
        elif key == Qt.Key.Key_A:
            self.set_show_all_layers(not self.show_all_layers)
        elif key == Qt.Key.Key_S:
            self.set_show_sea_level(not self.show_sea_level)
