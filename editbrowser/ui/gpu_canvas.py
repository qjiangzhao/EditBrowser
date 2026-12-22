"""The genome browser's view drawn on the GPU (Metal on macOS, D3D on Windows,
Vulkan / OpenGL on Linux, through Qt's RHI).

The track view's viewport is a ``QRhiWidget``. Each frame has two layers:

* **reads** — every read of a mapping track lives on the GPU as instanced rectangles,
  in *bases* across and pixels down, one buffer per chunk of the genome. Panning and
  zooming only change two numbers per chunk (where the chunk starts on screen, and
  pixels per base), so nothing is redrawn on the CPU and nothing is copied back;
* **overlay** — everything else (ruler, names, annotations, coverage, labels, guides)
  is painted with QPainter into an image exactly as before, then drawn over the reads.
  Where reads are shown the overlay is left transparent (see ``punch``).

When no GPU device can be made (the offscreen platform of the tests, a remote
desktop without acceleration, ``EDITBROWSER_GPU=0``), the view keeps its ordinary
QWidget viewport and the CPU tiles.

Rebuild the shaders after editing them (from the repo root):

    .venv/bin/pyside6-qsb --qt6 -o editbrowser/ui/shaders/reads.vert.qsb editbrowser/ui/shaders/reads.vert
    (same for reads.frag, overlay.vert, overlay.frag)
"""

from __future__ import annotations

import os
import time
from collections import OrderedDict
from pathlib import Path

import numpy as np
from PySide6.QtCore import QByteArray, QPoint, QRect, QRectF, QSize, Qt
from PySide6.QtGui import (
    QColor,
    QImage,
    QPainter,
    QRhi,
    QRhiBuffer,
    QRhiDepthStencilClearValue,
    QRhiInitParams,
    QRhiSwapChain,
    QRhiGraphicsPipeline,
    QRhiSampler,
    QRhiScissor,
    QRhiShaderResourceBinding,
    QRhiShaderStage,
    QRhiTexture,
    QRhiTextureCopyDescription,
    QRhiTextureSubresourceUploadDescription,
    QRhiTextureUploadDescription,
    QRhiTextureUploadEntry,
    QRhiVertexInputAttribute,
    QRhiVertexInputBinding,
    QRhiVertexInputLayout,
    QRhiViewport,
    QShader,
)
from PySide6.QtWidgets import QApplication, QRhiWidget

_SHADER_DIR = Path(__file__).resolve().parent / "shaders"

# instance: geo (x_bp, w_bp, y_px, h_px), extra (min_w_px, x_off_px, shape, read_len),
# colour (r, g, b, a straight)
FIELDS = 12
STRIDE = FIELDS * 4
SHAPE_RECT = 0.0
SHAPE_TIP_RIGHT = 1.0       # forward read: the last block ends in a point
SHAPE_TIP_LEFT = 2.0        # reverse read: the first block starts with a point
SHAPE_MISMATCH = 3.0        # shown only from the mismatch zoom on
SHAPE_CLIP = 4.0            # soft-clip mark
SHAPE_ABSOLUTE = 5.0        # logical pixels (a job's background)
SHAPE_MARKER = 6.0          # fixed pixel width (min_w) centred on x (insertion tick)
SHAPE_OPEN = 7.0            # a short deletion cut open, only when a pixel wide or more
SHAPE_OPEN_LINE = 8.0       # the thin line across it (same rule)

GPU_CACHE_BYTES = 192_000_000     # read geometry kept on the GPU
_UBUF_SIZE = 64 + 16 + 16


SETTING = "display/gpu_reads"      # Settings > Graphics > Use GPU acceleration


def default_on() -> bool:
    """On by default on every system (qian 2026-12-16; measured on macOS / Metal
    only). Where no graphics device can be made the view falls back to the CPU."""
    return True


# The graphics card in use, for Settings > Graphics (set when a GPU view gets its
# device), and whether a GPU view could not be made on this computer (_FAILED, or
# _SOFTWARE: only a software renderer such as Mesa llvmpipe, slower than the CPU view).
_DEVICE: str | None = None
_FAILED = False
_SOFTWARE: str | None = None


def _note_device(rhi) -> bool:
    """Remember the device name and API of ``rhi`` (e.g. "Apple M2 Pro (Metal)").
    False when it is a software renderer: the GPU view then gives way to the CPU
    view (EDITBROWSER_GPU_SOFTWARE=1 keeps it, for tests)."""
    global _DEVICE, _FAILED, _SOFTWARE
    try:
        info = rhi.driverInfo()
        name = info.deviceName
        name = bytes(name).decode("utf-8", "replace") if not isinstance(name, str) else name
        name = name.strip() or "Graphics card"
        if " (" in name:                  # OpenGL renderer strings carry versions
            name = name.split(" (", 1)[0]
        api = str(rhi.backendName() or "").strip()
        label = f"{name} ({api})" if api else name
        try:
            from PySide6.QtGui import QRhiDriverInfo

            cpu = info.deviceType == QRhiDriverInfo.DeviceType.CpuDevice
        except Exception:  # noqa: BLE001
            cpu = False
        cpu = cpu or any(
            k in name.lower() for k in ("llvmpipe", "softpipe", "swiftshader",
                                        "basic render"))
        if cpu and os.environ.get("EDITBROWSER_GPU_SOFTWARE") != "1":
            _SOFTWARE, _DEVICE = name, None
            return False
        _DEVICE, _FAILED, _SOFTWARE = label, False, None
    except Exception:  # noqa: BLE001
        pass
    return True


def _note_failed() -> None:
    global _FAILED
    _FAILED = True


def env_forced() -> bool:
    """EDITBROWSER_GPU is set, so it wins over the saved choice."""
    return bool(os.environ.get("EDITBROWSER_GPU", "").strip())


def status_text() -> str:
    """One grey line for Settings: the graphics card the reads are drawn with."""
    if not wanted():
        return ""
    if _DEVICE:
        return f"In use: {_DEVICE}."
    if _SOFTWARE:
        return (f"Only a software renderer was found ({_SOFTWARE}), so reads are "
                "drawn on the CPU.")
    if _FAILED:
        return "No usable graphics card was found, so reads are drawn on the CPU."
    return "The graphics card is named here once reads are shown."


def wanted() -> bool:
    """The user's choice: EDITBROWSER_GPU=1 / 0 wins, else Display > Draw reads on
    the GPU (default: ``default_on()``). Without a working GPU the CPU view is used."""
    env = os.environ.get("EDITBROWSER_GPU", "").strip().lower()
    if env:
        return env not in {"0", "false", "no", "off"}
    try:
        from PySide6.QtCore import QSettings

        v = QSettings().value(SETTING, None)
        if v is None:
            return default_on()
        return v in (True, "true", "1", 1)
    except Exception:  # noqa: BLE001
        return False


def enabled() -> bool:
    """Whether to try the GPU view at all (the switch, and a platform that can show
    it)."""
    if not wanted():
        return False
    app = QApplication.instance()
    return app is not None and app.platformName() not in {"offscreen", "minimal"}


def _load_shader(name: str) -> QShader:
    shader = QShader.fromSerialized((_SHADER_DIR / name).read_bytes())
    if not shader.isValid():
        raise RuntimeError(f"invalid shader {name}")
    return shader


def _bytes(arr: np.ndarray) -> QByteArray:
    return QByteArray(np.ascontiguousarray(arr, dtype=np.float32).tobytes())


def _device_region(region, img: QImage):
    """``region`` (view pixels) in the image's device pixels, rounded outwards (to
    whole device pixels only: a pixel more each side was sent to the GPU unpainted,
    and once moved by a scroll it stood as a stale column in a coverage track)."""
    from PySide6.QtGui import QRegion

    dpr = img.devicePixelRatio() if img is not None else 1.0
    out = QRegion()
    W = img.width() if img is not None else 1 << 30
    H = img.height() if img is not None else 1 << 30
    for r in region:
        x0 = max(0, int(np.floor(r.x() * dpr)))
        y0 = max(0, int(np.floor(r.y() * dpr)))
        x1 = min(W, int(np.ceil((r.x() + r.width()) * dpr)))
        y1 = min(H, int(np.ceil((r.y() + r.height()) * dpr)))
        if x1 > x0 and y1 > y0:
            out = out.united(QRect(x0, y0, x1 - x0, y1 - y0))
    return out


class ReadJob:
    """Reads of one track drawn this frame: where (scissor, device pixels) and which
    chunks, each with the x of its first base on screen."""

    __slots__ = ("bg", "draws", "rect", "scissor", "y")

    def __init__(self, rect: QRectF, scissor: QRect, y: float, bg: QColor) -> None:
        self.rect = rect            # logical viewport pixels, for the background quad
        self.scissor = scissor      # device pixels, top-left origin
        self.y = y                  # logical y of the rows' top
        self.bg = bg
        self.draws: list = []       # (GpuChunk, x of its first base, show mismatches)


class GpuChunk:
    """Instances of one chunk of reads (CPU copy until uploaded), and its buffer."""

    __slots__ = ("buf", "data", "mism", "mbuf", "nbytes", "uploaded", "muploaded")

    def __init__(self, data: np.ndarray) -> None:
        self.data = np.ascontiguousarray(data, dtype=np.float32).reshape(-1, FIELDS)
        self.mism: np.ndarray | None = None
        self.buf = None
        self.mbuf = None
        self.uploaded = False
        self.muploaded = False
        self.nbytes = self.data.nbytes

    def set_mismatches(self, data: np.ndarray) -> None:
        self.mism = np.ascontiguousarray(data, dtype=np.float32).reshape(-1, FIELDS)
        self.muploaded = False
        self.nbytes = self.data.nbytes + self.mism.nbytes

    def release(self) -> None:
        for b in (self.buf, self.mbuf):
            if b is not None:
                try:
                    b.destroy()
                except Exception:  # noqa: BLE001, S110
                    pass
        self.buf = self.mbuf = None
        self.uploaded = self.muploaded = False


class ChunkCache:
    """Least recently used read chunks, under a byte budget."""

    def __init__(self, limit: int = GPU_CACHE_BYTES) -> None:
        self.limit = limit
        self._d: OrderedDict = OrderedDict()
        self._bytes = 0

    def get(self, key):
        got = self._d.get(key)
        if got is not None:
            self._d.move_to_end(key)
        return got

    def put(self, key, chunk: GpuChunk) -> None:
        old = self._d.pop(key, None)
        if old is not None:
            self._bytes -= old.nbytes
            old.release()
        self._d[key] = chunk
        self._bytes += chunk.nbytes
        self.trim()

    def grew(self, chunk: GpuChunk, before: int) -> None:
        self._bytes += chunk.nbytes - before
        self.trim()

    def trim(self, keep=()) -> None:
        while self._bytes > self.limit and len(self._d) > 1:
            key, old = next(iter(self._d.items()))
            if key in keep:
                break
            self._d.popitem(last=False)
            self._bytes -= old.nbytes
            old.release()

    def drop_track(self, tid: int) -> None:
        for key in [k for k in self._d if k[0] == tid]:
            old = self._d.pop(key)
            self._bytes -= old.nbytes
            old.release()

    def clear(self) -> None:
        for old in self._d.values():
            old.release()
        self._d.clear()
        self._bytes = 0

    def __len__(self) -> int:
        return len(self._d)


class GpuViewport(QRhiWidget):
    """The track view's viewport: the read layer on the GPU under a QPainter overlay."""

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.overlay: QImage | None = None
        self.jobs: list[ReadJob] = []
        self.chunks = ChunkCache()
        self.failed = False          # no device: the canvas goes back to the CPU view
        self.on_failed = None
        self.paint_now = None        # the owner's frame (overlay + reads) drawn at once
        # what of the overlay the next frame paints again: a sideways scroll shifts
        # its pixels and asks only for the strip coming in (as the CPU view does);
        # anything else redraws it whole
        self._dirty_full = True
        self._dirty = None
        self.frames = 0
        self._built = False
        self._ubufs: list = []       # one uniform block per draw of a frame
        self._srbs: list = []
        self._pipe = None
        self._opipe = None
        self._osrb = None
        self._oubuf = None
        self._otex = None
        self._otex2 = self._osrb2 = None
        self._fresh = False
        self._sampler = None
        self._bgbuf = None
        self._bgcap = 0
        self._keep: list = []

    # ------------------------------------------------------------- frame from the canvas

    def target(self, dpr: float, widget=None) -> QImage:
        """The overlay image for this frame (device pixels). Its DPI is the widget's, so fonts come out the size they do on screen."""
        w = max(1, int(round(self.width() * dpr)))
        h = max(1, int(round(self.height() * dpr)))
        img = self.overlay
        if img is None or img.width() != w or img.height() != h:
            img = self.overlay = QImage(w, h, QImage.Format.Format_RGBA8888_Premultiplied)
            img.fill(Qt.GlobalColor.transparent)
            self._dirty_full = True
        # not cleared each frame: the view paints its background over all of it
        # (on a Retina screen that clear alone was ~5 ms a frame)
        img.setDevicePixelRatio(dpr)
        src = widget if widget is not None else self
        img.setDotsPerMeterX(int(round(src.logicalDpiX() / 0.0254)))
        img.setDotsPerMeterY(int(round(src.logicalDpiY() / 0.0254)))
        self.jobs = []
        return img

    def begin(self, img: QImage, region=None) -> QPainter:
        """A painter on the overlay set up as Qt sets one up on the widget itself.
        ``region`` (view pixels) limits every stroke, as the system clip of a widget
        does: code that turns clipping off still paints only there."""
        from PySide6.QtGui import QRegion

        eng = img.paintEngine()
        if eng is not None:
            eng.setSystemClip(QRegion() if region is None else _device_region(region, img))
        p = QPainter(img)
        pal = self.palette()
        p.setFont(self.font())
        p.setPen(pal.color(self.foregroundRole()))
        p.setBackground(pal.brush(self.backgroundRole()))
        p.setLayoutDirection(self.layoutDirection())
        return p

    # ------------------------------------------------------------ partial frames

    def update(self, *args) -> None:
        """Any ask to draw again from the view's code redraws the overlay whole."""
        self._dirty_full = True
        super().update()

    def update_part(self, region) -> None:
        """Draw only ``region`` of the overlay again (its other pixels stay)."""
        from PySide6.QtGui import QRegion

        self._dirty = QRegion(region) if self._dirty is None else self._dirty.united(region)
        super().update()

    def take_dirty(self):
        """The region the coming frame paints (the whole view unless only parts were
        asked for since the last frame)."""
        from PySide6.QtGui import QRegion

        part = self._dirty
        full = self._dirty_full or part is None or self.overlay is None
        self._dirty_full = False
        self._dirty = None
        ops = self.__dict__.setdefault("_ops", [])
        if full:
            ops[:] = [("full",)]
            return QRegion(self.rect())
        img = self.overlay
        ops.append(("up", [r for r in _device_region(part, img)]))
        return part

    def shift(self, dx: int, rect: QRect) -> bool:
        """Move the overlay pixels inside ``rect`` (view pixels) sideways by ``dx``;
        the strip that comes in is left to be drawn. False when it cannot be done
        (no overlay yet, or a fractional device-pixel shift)."""
        img = self.overlay
        if img is None or not dx:
            return img is not None
        dpr = img.devicePixelRatio()
        ddx = dx * dpr
        if abs(ddx - round(ddx)) > 1e-6:
            return False
        ddx = int(round(ddx))
        x0 = max(0, int(round(rect.x() * dpr)))
        y0 = max(0, int(round(rect.y() * dpr)))
        x1 = min(img.width(), int(round((rect.x() + rect.width()) * dpr)))
        y1 = min(img.height(), int(round((rect.y() + rect.height()) * dpr)))
        if x1 - x0 <= abs(ddx) or y1 <= y0:
            return True
        self.__dict__.setdefault("_ops", []).append(("shift", ddx, x0, y0, x1, y1))
        part = getattr(self, "_dirty", None)
        if part is not None:
            # parts asked for since the last frame are not drawn yet: what is there
            # now moves with the shift, so their places move too (two scroll steps
            # in one frame left a stale column where the first step's strip went)
            from PySide6.QtGui import QRegion

            box = QRegion(rect)
            inside = part.intersected(box)
            if not inside.isEmpty():
                self._dirty = part.united(inside.translated(dx, 0).intersected(box))
        if getattr(self, "GPU_ONLY_SHIFT", False):
            # the native window: only the GPU texture moves. The image's pixels there
            # go stale, but every later paint redraws its region whole (background
            # first) and only painted regions are sent, so they are never read
            # (saves copying ~15 MB a pan frame on a Retina view)
            return True
        bpl = img.bytesPerLine()
        a = np.frombuffer(img.bits(), np.uint8).reshape(img.height(), bpl)
        row = a[y0:y1]
        b0, b1 = x0 * 4, x1 * 4
        d = ddx * 4
        if d > 0:
            row[:, b0 + d:b1] = row[:, b0:b1 - d].copy()
        else:
            row[:, b0:b1 + d] = row[:, b0 - d:b1].copy()
        return True

    # A QRhiWidget paints on the next frame only: repaint() and grab() (tests, a
    # picture of the view) would otherwise see the frame before.
    def repaint(self, *args) -> None:
        if self.paint_now is not None and not self.failed:
            self.paint_now()
        super().update(*args)

    def grab(self, rect=None):
        from PySide6.QtGui import QPixmap

        if self.paint_now is not None and not self.failed:
            self.paint_now()
        img = self.grabFramebuffer()
        if img.isNull():
            return super().grab() if rect is None else super().grab(rect)
        img.setDevicePixelRatio(self.devicePixelRatioF())
        pm = QPixmap.fromImage(img)
        pm.setDevicePixelRatio(self.devicePixelRatioF())
        if rect is not None and rect.isValid():
            dpr = self.devicePixelRatioF()
            pm = pm.copy(QRect(int(rect.x() * dpr), int(rect.y() * dpr),
                               int(rect.width() * dpr), int(rect.height() * dpr)))
            pm.setDevicePixelRatio(dpr)
        return pm

    @staticmethod
    def punch(p: QPainter, rect: QRectF) -> None:
        """Make the overlay transparent over ``rect`` so the reads under it show
        (anything painted afterwards, labels and marks, stays on top)."""
        p.save()
        p.setCompositionMode(QPainter.CompositionMode.CompositionMode_Clear)
        p.fillRect(rect, Qt.GlobalColor.transparent)
        p.restore()

    # ------------------------------------------------------------------- RHI resources

    def initialize(self, cb) -> None:  # noqa: ARG002
        rhi = self.rhi()
        self._release_gpu()
        if rhi is None:
            self._fail()
            return
        if not _note_device(rhi):
            self._fail()
            return
        try:
            self._sampler = rhi.newSampler(QRhiSampler.Filter.Nearest,
                                           QRhiSampler.Filter.Nearest,
                                           QRhiSampler.Filter.None_,
                                           QRhiSampler.AddressMode.ClampToEdge,
                                           QRhiSampler.AddressMode.ClampToEdge)
            self._sampler.create()
            self._oubuf = rhi.newBuffer(QRhiBuffer.Type.Dynamic,
                                        QRhiBuffer.UsageFlag.UniformBuffer, 64)
            self._oubuf.create()
            self._built = True
        except Exception:  # noqa: BLE001
            self._fail()

    def _fail(self) -> None:
        self._built = False
        _note_failed()
        if not self.failed:
            self.failed = True
            cb = self.on_failed
            if cb is not None:
                from PySide6.QtCore import QTimer

                QTimer.singleShot(0, cb)

    def releaseResources(self) -> None:  # noqa: N802
        self._release_gpu()

    def _release_gpu(self) -> None:
        self.chunks.clear()
        self._ubufs, self._srbs = [], []
        self._pipe = self._opipe = self._osrb = self._otex = None
        self._otex2 = self._osrb2 = None
        self._bgbuf, self._bgcap = None, 0
        self._built = False

    def _blend(self, src):
        blend = QRhiGraphicsPipeline.TargetBlend()
        blend.enable = True
        blend.srcColor = src
        blend.dstColor = QRhiGraphicsPipeline.BlendFactor.OneMinusSrcAlpha
        blend.srcAlpha = QRhiGraphicsPipeline.BlendFactor.One
        blend.dstAlpha = QRhiGraphicsPipeline.BlendFactor.OneMinusSrcAlpha
        return blend

    def _uniform_slot(self, i: int):
        rhi = self.rhi()
        while len(self._ubufs) <= i:
            ub = rhi.newBuffer(QRhiBuffer.Type.Dynamic,
                               QRhiBuffer.UsageFlag.UniformBuffer, _UBUF_SIZE)
            ub.create()
            srb = rhi.newShaderResourceBindings()
            srb.setBindings([QRhiShaderResourceBinding.uniformBuffer(
                0, QRhiShaderResourceBinding.StageFlag.VertexStage, ub)])
            srb.create()
            self._ubufs.append(ub)
            self._srbs.append(srb)
        return self._ubufs[i], self._srbs[i]

    def _reads_pipeline(self):
        if self._pipe is not None:
            return self._pipe
        rhi = self.rhi()
        _ub, srb = self._uniform_slot(0)
        layout = QRhiVertexInputLayout()
        layout.setBindings([QRhiVertexInputBinding(
            STRIDE, QRhiVertexInputBinding.Classification.PerInstance)])
        layout.setAttributes([
            QRhiVertexInputAttribute(0, 0, QRhiVertexInputAttribute.Format.Float4, 0),
            QRhiVertexInputAttribute(0, 1, QRhiVertexInputAttribute.Format.Float4, 16),
            QRhiVertexInputAttribute(0, 2, QRhiVertexInputAttribute.Format.Float4, 32),
        ])
        ps = rhi.newGraphicsPipeline()
        ps.setShaderStages([
            QRhiShaderStage(QRhiShaderStage.Type.Vertex, _load_shader("reads.vert.qsb")),
            QRhiShaderStage(QRhiShaderStage.Type.Fragment, _load_shader("reads.frag.qsb")),
        ])
        ps.setVertexInputLayout(layout)
        ps.setShaderResourceBindings(srb)
        ps.setRenderPassDescriptor(self.renderTarget().renderPassDescriptor())
        ps.setTopology(QRhiGraphicsPipeline.Topology.Triangles)
        ps.setFlags(QRhiGraphicsPipeline.Flag.UsesScissor)
        ps.setTargetBlends([self._blend(QRhiGraphicsPipeline.BlendFactor.One)])
        if not ps.create():
            raise RuntimeError("reads pipeline")
        self._pipe = ps
        return ps

    def _overlay_pipeline(self, update, w: int, h: int):
        rhi = self.rhi()
        self._fresh = False
        if self._otex is None or self._otex.pixelSize() != QSize(w, h):
            # two textures: a sideways scroll copies one into the other, shifted
            pair = []
            for _k in range(2):
                tex = rhi.newTexture(QRhiTexture.Format.RGBA8, QSize(w, h), 1,
                                     QRhiTexture.Flag.UsedAsTransferSource)
                if not tex.create():
                    raise RuntimeError("overlay texture")
                srb = rhi.newShaderResourceBindings()
                srb.setBindings([
                    QRhiShaderResourceBinding.uniformBuffer(
                        0, QRhiShaderResourceBinding.StageFlag.VertexStage, self._oubuf),
                    QRhiShaderResourceBinding.sampledTexture(
                        1, QRhiShaderResourceBinding.StageFlag.FragmentStage,
                        tex, self._sampler),
                ])
                srb.create()
                pair.append((tex, srb))
            (self._otex, self._osrb), (self._otex2, self._osrb2) = pair
            self._fresh = True
            self._opipe = None
        if self._opipe is None:
            ps = rhi.newGraphicsPipeline()
            ps.setShaderStages([
                QRhiShaderStage(QRhiShaderStage.Type.Vertex,
                                _load_shader("overlay.vert.qsb")),
                QRhiShaderStage(QRhiShaderStage.Type.Fragment,
                                _load_shader("overlay.frag.qsb")),
            ])
            ps.setVertexInputLayout(QRhiVertexInputLayout())
            ps.setShaderResourceBindings(self._osrb)
            ps.setRenderPassDescriptor(self.renderTarget().renderPassDescriptor())
            ps.setTopology(QRhiGraphicsPipeline.Topology.Triangles)
            ps.setTargetBlends([self._blend(QRhiGraphicsPipeline.BlendFactor.One)])
            if not ps.create():
                raise RuntimeError("overlay pipeline")
            self._opipe = ps
        return self._opipe

    def _vbuf(self, chunk: GpuChunk, update, mism: bool):
        data = chunk.mism if mism else chunk.data
        if data is None or not len(data):
            return None
        buf = chunk.mbuf if mism else chunk.buf
        done = chunk.muploaded if mism else chunk.uploaded
        if buf is None:
            buf = self.rhi().newBuffer(QRhiBuffer.Type.Immutable,
                                       QRhiBuffer.UsageFlag.VertexBuffer, data.nbytes)
            if not buf.create():
                return None
            if mism:
                chunk.mbuf = buf
            else:
                chunk.buf = buf
            done = False
        if not done:
            update.uploadStaticBuffer(buf, 0, _bytes(data))
            if mism:
                chunk.muploaded = True
            else:
                chunk.uploaded = True
        return buf

    def _upload_overlay(self, update, img: QImage) -> None:
        """Bring the overlay texture up to the image: only the parts painted since
        the last frame, after shifting the texture on the GPU as the image was
        shifted (a whole Retina image was ~16 MB to send every frame)."""
        owner = getattr(self, "host", self)
        ops = owner.__dict__.get("_ops") or []
        owner._ops = []
        kinds = [o[0] for o in ops]
        # an upload before a shift: the image was shifted after it was painted, so
        # its rectangle no longer holds what was painted there; send it whole. With
        # GPU-only shifts the image is never shifted: the ops go over in order.
        gpu_only = getattr(owner, "GPU_ONLY_SHIFT", False)
        stale = (self._fresh or "full" in kinds
                 or (not gpu_only and "up" in kinds
                     and "shift" in kinds[kinds.index("up"):]))
        if stale or img.width() != self._otex.pixelSize().width():
            update.uploadTexture(self._otex, img)
            if gpu_only and "full" not in kinds:
                # the image may hold stale scrolled parts: paint it whole next frame
                owner._dirty_full = True
                QTimer.singleShot(0, owner.update)
            return
        i = 0
        while i < len(ops):
            if ops[i][0] == "shift":
                # every shift of this frame: one copy of the whole texture, then the
                # shifted rectangles over it, then the two swap
                # what the shifted rectangles and the next upload leave uncovered
                # must come over unshifted (a pan frame covers it all: no copy)
                from PySide6.QtGui import QRegion

                size = self._otex.pixelSize()
                left = QRegion(QRect(QPoint(0, 0), size))
                j = i
                while j < len(ops) and ops[j][0] == "shift":
                    _k, _d, x0, y0, x1, y1 = ops[j]
                    left = left.subtracted(QRegion(QRect(x0, y0, x1 - x0, y1 - y0)))
                    j += 1
                if j < len(ops) and ops[j][0] == "up":
                    for r in ops[j][1]:
                        left = left.subtracted(QRegion(r))
                for r in left:
                    d = QRhiTextureCopyDescription()
                    d.setPixelSize(r.size())
                    d.setSourceTopLeft(r.topLeft())
                    d.setDestinationTopLeft(r.topLeft())
                    update.copyTexture(self._otex2, self._otex, d)
                while i < len(ops) and ops[i][0] == "shift":
                    _k, ddx, x0, y0, x1, y1 = ops[i]
                    w = (x1 - x0) - abs(ddx)
                    if w > 0 and y1 > y0:
                        d = QRhiTextureCopyDescription()
                        d.setPixelSize(QSize(w, y1 - y0))
                        if ddx > 0:
                            d.setSourceTopLeft(QPoint(x0, y0))
                            d.setDestinationTopLeft(QPoint(x0 + ddx, y0))
                        else:
                            d.setSourceTopLeft(QPoint(x0 - ddx, y0))
                            d.setDestinationTopLeft(QPoint(x0, y0))
                        update.copyTexture(self._otex2, self._otex, d)
                    i += 1
                self._otex, self._otex2 = self._otex2, self._otex
                self._osrb, self._osrb2 = self._osrb2, self._osrb
                continue
            for r in ops[i][1]:
                sub = QRhiTextureSubresourceUploadDescription(img)
                sub.setSourceTopLeft(QPoint(r.x(), r.y()))
                sub.setSourceSize(QSize(r.width(), r.height()))
                sub.setDestinationTopLeft(QPoint(r.x(), r.y()))
                update.uploadTexture(self._otex, QRhiTextureUploadDescription(
                    QRhiTextureUploadEntry(0, 0, sub)))
            i += 1

    def _bg_buffer(self, n: int):
        if self._bgbuf is not None and n <= self._bgcap:
            return self._bgbuf
        cap = max(16, self._bgcap)
        while cap < n:
            cap *= 2
        self._bgbuf = self.rhi().newBuffer(QRhiBuffer.Type.Dynamic,
                                           QRhiBuffer.UsageFlag.VertexBuffer, cap * STRIDE)
        self._bgbuf.create()
        self._bgcap = cap
        return self._bgbuf

    # ----------------------------------------------------------------------- the frame

    def render(self, cb, *args) -> None:
        if args or not hasattr(cb, "beginPass"):
            # QWidget.render(target, ...) from Python shares the name
            from PySide6.QtWidgets import QWidget

            QWidget.render(self, cb, *args)
            return
        if not self._built:
            return
        try:
            self._render(cb)
            self.frames += 1
        except Exception:  # noqa: BLE001 - never break the window: CPU view instead
            import traceback

            traceback.print_exc()
            self._fail()

    def _render(self, cb) -> None:
        rhi = self.rhi()
        rt = self.renderTarget()
        size = rt.pixelSize()
        pw, ph = size.width(), size.height()
        lw = max(1.0, float(self.width()))
        lh = max(1.0, float(self.height()))
        corr = np.asarray(rhi.clipSpaceCorrMatrix().data(), dtype=np.float32)  # column major
        update = rhi.nextResourceUpdateBatch()
        keep: list = []
        self._keep = keep
        img = self.overlay
        draw_overlay = img is not None and not img.isNull()
        if draw_overlay:
            if img.width() != pw or img.height() != ph:
                img = img.scaled(pw, ph)
            opipe = self._overlay_pipeline(update, pw, ph)
            update.updateDynamicBuffer(self._oubuf, 0, _bytes(corr))
            self._upload_overlay(update, img)
        jobs = self.jobs
        # one uniform block per (job, chunk) draw, plus the backgrounds
        bgs = []
        plan = []        # (scissor, slot, buffer, count)
        slot = 0
        pipe = self._reads_pipeline() if jobs else None
        for job in jobs:
            r = job.rect
            bg = job.bg
            bgs.append((r.x(), r.width(), r.y(), r.height(), 0, 0, SHAPE_ABSOLUTE, 0,
                        bg.redF(), bg.greenF(), bg.blueF(), 1.0))
        if bgs:
            bgbuf = self._bg_buffer(len(bgs))
            update.updateDynamicBuffer(bgbuf, 0, _bytes(np.asarray(bgs, np.float32)))
            ub, _srb = self._uniform_slot(slot)
            u = np.zeros(_UBUF_SIZE // 4, np.float32)
            u[:16] = corr
            u[16:20] = (lw, lh, 1.0, 1.0)
            update.updateDynamicBuffer(ub, 0, _bytes(u))
            bg_slot = slot
            slot += 1
        for k, job in enumerate(jobs):
            plan.append((job.scissor, bg_slot, "bg", k))
            for chunk, x0, ppb, clip_w, mism in job.draws:
                for which in ((False, True) if mism else (False,)):
                    buf = self._vbuf(chunk, update, which)
                    if buf is None:
                        continue
                    ub, _srb = self._uniform_slot(slot)
                    u = np.zeros(_UBUF_SIZE // 4, np.float32)
                    u[:16] = corr
                    u[16:20] = (lw, lh, ppb, clip_w)
                    u[20:24] = (x0, job.y, 1.0 if mism else 0.0, 0.0)
                    update.updateDynamicBuffer(ub, 0, _bytes(u))
                    n = len(chunk.mism if which else chunk.data)
                    plan.append((job.scissor, slot, buf, n))
                    slot += 1
        self.last_plan = [(n if buf != "bg" else -1) for _sc, _s, buf, n in plan]
        cb.beginPass(rt, QColor(0, 0, 0, 0), QRhiDepthStencilClearValue(), update)
        cb.setViewport(QRhiViewport(0, 0, float(pw), float(ph)))
        if plan:
            cb.setGraphicsPipeline(pipe)
            cb.setViewport(QRhiViewport(0, 0, float(pw), float(ph)))
            for sc, s, buf, n in plan:
                x, y, w, h = sc.x(), sc.y(), sc.width(), sc.height()
                if w <= 0 or h <= 0:
                    continue
                # QRhiScissor is always bottom-left based (OpenGL style) on every
                # backend; QRhi flips it itself for Metal / D3D / Vulkan.
                y = ph - (y + h)
                cb.setScissor(QRhiScissor(int(x), int(y), int(w), int(h)))
                cb.setShaderResources(self._srbs[s])
                if buf == "bg":
                    cb.setVertexInput(0, [(self._bgbuf, n * STRIDE)])
                    cb.draw(6, 1)
                else:
                    cb.setVertexInput(0, [(buf, 0)])
                    cb.draw(6, n)
        if draw_overlay:
            cb.setGraphicsPipeline(opipe)
            cb.setViewport(QRhiViewport(0, 0, float(pw), float(ph)))
            cb.setShaderResources(self._osrb)
            cb.draw(6)
        cb.endPass()
        self.chunks.trim()


# --------------------------------------------------------------------------------------
# The same GPU view in a native child window (test, EDITBROWSER_GPU_NATIVE=1)
#
# A QRhiWidget makes Qt composite the whole top-level window through the GPU, about
# 9 ms a frame on a Retina Mac. A native child window (QWindow in a window container)
# has its own swap chain that the system composites, so Qt's widget composition is
# left as it is. The host widget is the scroll area's viewport; the window over it
# draws the reads and the overlay, and hands mouse and wheel events to the host.

from PySide6.QtCore import QEvent, QTimer  # noqa: E402
from PySide6.QtGui import QSurface, QWindow  # noqa: E402
from PySide6.QtWidgets import QWidget  # noqa: E402


def native_wanted() -> bool:
    """The GPU view in its own native window (the system composites it; Qt's own
    compositing of a QRhiWidget cost about 9 ms a frame on the Mac). Default on
    macOS; EDITBROWSER_GPU_NATIVE=0 / 1 wins."""
    env = os.environ.get("EDITBROWSER_GPU_NATIVE", "").strip().lower()
    if env:
        return env in {"1", "true", "yes", "on"}
    import sys

    return sys.platform == "darwin"


class _RhiWindow(QWindow):
    """Draws the host's reads and overlay into its own swap chain."""

    _FORWARD = {QEvent.Type.MouseButtonPress, QEvent.Type.MouseButtonRelease,
                QEvent.Type.MouseButtonDblClick, QEvent.Type.MouseMove, QEvent.Type.Wheel,
                QEvent.Type.Enter, QEvent.Type.Leave, QEvent.Type.KeyPress,
                QEvent.Type.KeyRelease, QEvent.Type.NativeGesture, QEvent.Type.TouchBegin,
                QEvent.Type.TouchUpdate, QEvent.Type.TouchEnd, QEvent.Type.ContextMenu,
                QEvent.Type.DragEnter, QEvent.Type.DragMove, QEvent.Type.DragLeave,
                QEvent.Type.Drop}

    def __init__(self, host) -> None:
        super().__init__()
        self.host = host
        import sys

        self._impl = QRhi.Implementation.Metal if sys.platform == "darwin" \
            else QRhi.Implementation.OpenGLES2
        self.setSurfaceType(QSurface.SurfaceType.MetalSurface if sys.platform == "darwin"
                            else QSurface.SurfaceType.OpenGLSurface)
        self._r = None
        self._fallback = None
        self._sc = None
        self._rp = None
        self._rt = None
        self.frames = 0
        self._built = False
        self._ubufs, self._srbs = [], []
        self._pipe = self._opipe = self._osrb = self._oubuf = self._otex = None
        self._otex2 = self._osrb2 = None
        self._sampler = None
        self._bgbuf, self._bgcap = None, 0
        self._keep: list = []

    # what the shared drawing code asks for
    overlay = property(lambda self: self.host.overlay)
    jobs = property(lambda self: self.host.jobs)
    chunks = property(lambda self: self.host.chunks)

    def rhi(self):
        return self._r

    def renderTarget(self):  # noqa: N802
        return self._rt

    def _fail(self) -> None:
        self._built = False
        self.host._fail()

    # borrowed from the QRhiWidget version: they only use the names above
    _blend = GpuViewport._blend
    _uniform_slot = GpuViewport._uniform_slot
    _reads_pipeline = GpuViewport._reads_pipeline
    _overlay_pipeline = GpuViewport._overlay_pipeline
    _vbuf = GpuViewport._vbuf
    _bg_buffer = GpuViewport._bg_buffer
    _upload_overlay = GpuViewport._upload_overlay
    _render = GpuViewport._render

    def _init(self) -> bool:
        if self._r is not None:
            return True
        if getattr(self, "_dead", False):
            return False
        try:
            if self._impl == QRhi.Implementation.Metal:
                params = QRhiInitParams()
            else:
                from PySide6.QtGui import QRhiGles2InitParams

                params = QRhiGles2InitParams()
                self._fallback = QRhiGles2InitParams.newFallbackSurface()
                params.fallbackSurface = self._fallback
                params.window = self
            r = QRhi.create(self._impl, params)
            if r is None:
                self._fail()
                return False
            if not _note_device(r):
                self._dead = True           # a software renderer: the CPU view instead
                self._fail()
                return False
            self._r = r
            sc = r.newSwapChain()
            sc.setWindow(self)
            if os.environ.get("EDITBROWSER_GPU_NOVSYNC"):
                sc.setFlags(QRhiSwapChain.Flag.NoVSync)
            self._rp = sc.newCompatibleRenderPassDescriptor()
            sc.setRenderPassDescriptor(self._rp)
            self._sc = sc
            self._sampler = r.newSampler(QRhiSampler.Filter.Nearest, QRhiSampler.Filter.Nearest,
                                         QRhiSampler.Filter.None_,
                                         QRhiSampler.AddressMode.ClampToEdge,
                                         QRhiSampler.AddressMode.ClampToEdge)
            self._sampler.create()
            self._oubuf = r.newBuffer(QRhiBuffer.Type.Dynamic,
                                      QRhiBuffer.UsageFlag.UniformBuffer, 64)
            self._oubuf.create()
            self._built = True
            self._size = None
            return True
        except Exception:  # noqa: BLE001
            import traceback

            traceback.print_exc()
            self._fail()
            return False

    def frame(self, paint: bool = True) -> None:
        """Paint the overlay (the canvas's CPU part) and draw it all."""
        self.host._fit()
        if not self.isExposed() or not self._init():
            return
        try:
            px = self._sc.surfacePixelSize()
            if px.isEmpty():
                return
            if self._sc.currentPixelSize() != px:
                self._sc.createOrResize()
                self.host._dirty_full = True
            if paint and self.host.paint_now is not None:
                self.host.paint_now()
            if self._r.beginFrame(self._sc) != QRhi.FrameOpResult.FrameOpSuccess:
                return
            cb = self._sc.currentFrameCommandBuffer()
            self._rt = self._sc.currentFrameRenderTarget()
            self._render(cb)
            self._r.endFrame(self._sc)
            self.frames += 1
            self._last_frame = time.perf_counter()
        except Exception:  # noqa: BLE001 - never break the window: CPU view instead
            import traceback

            traceback.print_exc()
            self._fail()

    # off unless set: with the scroll bars quiet the screen already paces the frames
    # (one per refresh on the Mac, round 14); this cap then halved them to ~84 a second
    _MAX_FPS = os.environ.get("EDITBROWSER_GPU_MAXFPS", "0")

    def _min_gap(self) -> float:
        """Shortest time between two frames (EDITBROWSER_GPU_MAXFPS, frames a second;
        empty: a little under one screen refresh; 0: no limit)."""
        want = self._MAX_FPS
        if want == "0":
            return 0.0
        try:
            hz = float(want) if want else (self.screen().refreshRate() if self.screen() else 60.0)
        except Exception:  # noqa: BLE001
            hz = 60.0
        return 0.9 / max(30.0, hz)

    def _too_soon(self) -> bool:
        """An asked-for frame that comes before the screen can show another one is
        drawn later instead, once (all asks in between share it)."""
        gap = self._min_gap()
        left = gap - (time.perf_counter() - getattr(self, "_last_frame", 0.0))
        if gap <= 0 or left <= 0:
            return False
        if not getattr(self, "_later", False):
            self._later = True
            QTimer.singleShot(max(1, int(left * 1000 + 0.5)), Qt.TimerType.PreciseTimer,
                              self._later_frame)
        return True

    def _later_frame(self) -> None:
        self._later = False
        try:
            self.frame()
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            self._fail()

    def event(self, e) -> bool:  # noqa: D401
        t = e.type()
        try:
            if t == QEvent.Type.UpdateRequest:
                if not self._too_soon():
                    self.frame()
                return True
            if t == QEvent.Type.Expose:
                if self.isExposed():
                    self.host._dirty_full = True
                    self.frame()
                return True
            if t == QEvent.Type.Resize:
                # the swap chain follows on the next frame (see GpuHost._fit)
                self.host._dirty_full = True
                self.requestUpdate()
            if t in self._FORWARD:
                if t == QEvent.Type.ContextMenu:
                    self._menu_seen = True
                QApplication.sendEvent(self.host, e)
                if t == _menu_trigger() and e.button() == Qt.MouseButton.RightButton:
                    self._menu_after(e)
                return True
        except Exception:  # noqa: BLE001
            return False
        return super().event(e)

    def _menu_after(self, e) -> None:
        """A right-click's context menu. Qt makes one only for a widget's own window
        (or, for a plain window like this one, only when the click was not taken):
        the canvas takes it, so its menus never opened while the GPU drew (qian,
        2026-12-16). Sent once the click is handled, unless Qt sent one itself."""
        from PySide6.QtGui import QContextMenuEvent

        self._menu_seen = False
        pos = e.position().toPoint()
        gpos = e.globalPosition().toPoint()
        mods = e.modifiers()

        def send():
            if getattr(self, "_menu_seen", False):
                return
            try:
                ev = QContextMenuEvent(QContextMenuEvent.Reason.Mouse, pos, gpos, mods)
                QApplication.sendEvent(self.host, ev)
            except Exception:  # noqa: BLE001, S110 - a Qt handler must not raise
                pass
        QTimer.singleShot(0, send)


def _menu_trigger():
    """The mouse event that opens a context menu here: the press, or the release
    where the platform says so (Windows)."""
    try:
        from PySide6.QtGui import QGuiApplication

        trig = QGuiApplication.styleHints().contextMenuTrigger()
        if trig == Qt.ContextMenuTrigger.Release:
            return QEvent.Type.MouseButtonRelease
        return QEvent.Type.MouseButtonPress
    except (AttributeError, RuntimeError):
        import sys

        return QEvent.Type.MouseButtonRelease if sys.platform == "win32" \
            else QEvent.Type.MouseButtonPress


class GpuHost(QWidget):
    """The viewport when the GPU view has its own native window: the window fills it
    and draws everything; this widget keeps the state the canvas talks to."""

    GPU_ONLY_SHIFT = os.environ.get("EDITBROWSER_GPU_CPU_SHIFT") != "1"

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.overlay: QImage | None = None
        self.jobs: list[ReadJob] = []
        self.chunks = ChunkCache()
        self.failed = False
        self.on_failed = None
        self.paint_now = None
        self._dirty_full = True
        self._dirty = None
        self.win = _RhiWindow(self)
        self.box = QWidget.createWindowContainer(self.win, self)
        self.box.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.box.setGeometry(self.rect())

    @property
    def frames(self) -> int:
        return self.win.frames

    def resizeEvent(self, e) -> None:  # noqa: N802
        self._fit()
        super().resizeEvent(e)

    def _fit(self) -> None:
        """The window over the whole viewport (the scroll area's event filter may
        keep resize events from this widget)."""
        if self.box.geometry() != self.rect():
            self.box.setGeometry(self.rect())
            self._dirty_full = True
            # a frame at the new size: a view that asks for none itself (the blank
            # "No genome" tab) kept its first, tiny picture, which the Mac stretched
            # over the whole view (qian 2026-12-16)
            self._ask_frame()

    def event(self, e) -> bool:
        if e.type() == QEvent.Type.CursorChange:
            try:
                self.win.setCursor(self.cursor())
            except Exception:  # noqa: BLE001, S110
                pass
        return super().event(e)

    def paintEvent(self, e) -> None:  # noqa: N802
        pass                                # the window draws it all

    def _fail(self) -> None:
        _note_failed()
        if not self.failed:
            self.failed = True
            if self.on_failed is not None:
                QTimer.singleShot(0, self.on_failed)

    # the same calls as GpuViewport
    target = GpuViewport.target
    begin = GpuViewport.begin
    punch = staticmethod(GpuViewport.punch)
    take_dirty = GpuViewport.take_dirty
    shift = GpuViewport.shift

    def _ask_frame(self) -> None:
        """The next frame: when the screen asks for one (requestUpdate), or with
        EDITBROWSER_GPU_NOW=1 at once. Waiting for the screen panned 1.5 ms faster
        on the Mac (round 6, 2026-12-15)."""
        if os.environ.get("EDITBROWSER_GPU_NOW") != "1":
            self.win.requestUpdate()
            return
        if not getattr(self, "_frame_queued", False):
            self._frame_queued = True
            QTimer.singleShot(0, self._queued_frame)

    def _queued_frame(self) -> None:
        self._frame_queued = False
        try:
            self.win.frame()
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            self._fail()

    def update(self, *args) -> None:
        self._dirty_full = True
        self._fit()
        self._ask_frame()

    def update_part(self, region) -> None:
        from PySide6.QtGui import QRegion

        self._dirty = QRegion(region) if self._dirty is None else self._dirty.united(region)
        self._ask_frame()

    def repaint(self, *args) -> None:
        self._dirty_full = True
        self.win.frame()

    def grabFramebuffer(self) -> QImage:  # noqa: N802
        """The overlay only, painted whole first (scrolls leave parts of the image
        stale; only the screen holds the reads)."""
        if self.paint_now is not None and not self.failed:
            self._dirty_full = True
            self.paint_now()
        return self.overlay.copy() if self.overlay is not None else QImage()
