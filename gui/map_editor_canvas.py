"""The map in the editor: picking, dragging and renaming things in the picture itself.

The picture is painted once into an image and shown from there; while something is
dragged, only that is painted again, so that maps with many thousand cut sites stay
quick. The canvas changes nothing itself but calls the methods of the session.
"""

from __future__ import annotations

import dataclasses
import enum
import math
from dataclasses import dataclass

import numpy
from PySide6.QtCore import QEvent, QLineF, QPoint, QPointF, QRectF, QSize, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QContextMenuEvent,
    QFont,
    QHelpEvent,
    QImage,
    QKeyEvent,
    QMouseEvent,
    QPainter,
    QPainterPath,
    QPainterPathStroker,
    QPaintEvent,
    QPalette,
    QPen,
    QResizeEvent,
    QTransform,
    QWheelEvent,
)
from PySide6.QtWidgets import QScrollArea, QToolTip, QWidget

from gui.map_drawing import (
    ArcTextElement,
    LineElement,
    MapDrawing,
    MapElement,
    PathElement,
    TextElement,
    paint_drawing,
)
from gui.map_editor import MapEditSession, Scope
from gui.map_editor_apply import arc_band, is_text, tight_rect
from gui.map_editor_edits import (
    NO_EDITS,
    TRANSPARENT,
    MapEdits,
    Note,
    NoteKind,
)
from gui.map_editor_text import RunEdit

MIN_ZOOM, MAX_ZOOM = 0.1, 12.0
_MARGIN = 24
_CLICK_REACH = 4.0  # pixels
_SNAP_REACH = 5.0
_HANDLE = 4.0  # half the side of a handle
_MAX_OUTLINES = 400
_NUDGE, _FAR_NUDGE = 1.0, 10.0
#: Images larger than this are painted afresh instead of being kept.
_MAX_IMAGE = 24_000_000


class Preview(enum.Enum):
    """How the picture is shown; what is exported is never affected."""

    EDITED = "edited"
    ORIGINAL = "original"
    GRAYSCALE = "grayscale"
    PROTANOPIA = "protanopia"
    DEUTERANOPIA = "deuteranopia"
    TRITANOPIA = "tritanopia"


# Machado, Oliveira and Fernandes (2009), severity 1.0, on linear RGB.
_COLOR_BLINDNESS = {
    Preview.PROTANOPIA: (
        (0.152286, 1.052583, -0.204868),
        (0.114503, 0.786281, 0.099216),
        (-0.003882, -0.048116, 1.051998),
    ),
    Preview.DEUTERANOPIA: (
        (0.367322, 0.860646, -0.227968),
        (0.280085, 0.672501, 0.047413),
        (-0.011820, 0.042940, 0.968881),
    ),
    Preview.TRITANOPIA: (
        (1.255528, -0.076749, -0.178779),
        (-0.078411, 0.930809, 0.147602),
        (0.004733, 0.691367, 0.303900),
    ),
}


def simulated(image: QImage, preview: Preview) -> QImage:
    """An image as it would look in print without colours, or to someone who does not
    tell some of them apart."""
    if preview in (Preview.EDITED, Preview.ORIGINAL):
        return image
    ratio = image.devicePixelRatio()
    image = image.convertToFormat(QImage.Format.Format_RGBA8888)
    height, width = image.height(), image.width()
    buffer = numpy.frombuffer(image.constBits(), numpy.uint8)
    pixels = buffer.reshape(height, image.bytesPerLine())[:, : width * 4].reshape(height, width, 4)
    # Only as many colours as the picture has are worked out, not every pixel.
    packed = pixels.copy().view(numpy.uint32).reshape(-1)
    colors, where = numpy.unique(packed, return_inverse=True)
    rgba = colors.view(numpy.uint8).reshape(-1, 4).copy()
    values = rgba[:, :3] / 255.0
    linear = numpy.where(values <= 0.04045, values / 12.92, ((values + 0.055) / 1.055) ** 2.4)
    if preview is Preview.GRAYSCALE:
        gray = linear @ numpy.array([0.2126, 0.7152, 0.0722])
        linear = numpy.repeat(gray[:, None], 3, axis=1)
    else:
        linear = linear @ numpy.array(_COLOR_BLINDNESS[preview]).T
    linear = numpy.clip(linear, 0.0, 1.0)
    values = numpy.where(linear <= 0.0031308, linear * 12.92, 1.055 * linear ** (1 / 2.4) - 0.055)
    rgba[:, :3] = numpy.rint(values * 255).astype(numpy.uint8)
    result = rgba.view(numpy.uint32).reshape(-1)[where].reshape(height, width)
    data = result.tobytes()
    out = QImage(data, width, height, width * 4, QImage.Format.Format_RGBA8888).copy()
    out.setDevicePixelRatio(ratio)
    return out


@dataclass
class _Drag:
    """Something being dragged: texts and notes, an end of a note, or a rubber band."""

    start: QPointF  # in units of the drawing
    groups: tuple[str, ...] = ()
    handle: int | None = None
    edits: MapEdits | None = None
    moved: bool = False
    add: bool = False
    end: QPointF | None = None
    guides: tuple[QLineF, ...] = ()


class MapCanvas(QWidget):
    """Shows the picture of a session and lets the user work on it."""

    zoom_changed = Signal()
    context_menu_requested = Signal(QPoint)
    hovered = Signal(str)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._session: MapEditSession | None = None
        self._zoom = 1.0
        self._fit = True
        self._preview = Preview.EDITED
        self._hover: str | None = None
        self._drag: _Drag | None = None
        self._image: QImage | None = None
        self._image_key: tuple | None = None
        self._index: list[tuple[MapElement, tuple[float, float, float, float]]] | None = None
        self._editor: RunEdit | None = None
        self._edited_group = ""
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setAccessibleName(self.tr("Map"))
        self.setBackgroundRole(QPalette.ColorRole.Window)

    # ------------------------------------------------------------- what is shown

    @property
    def session(self) -> MapEditSession | None:
        return self._session

    def set_session(self, session: MapEditSession | None) -> None:
        if session is self._session:
            return
        self.finish_text(False)
        if self._session is not None:
            self._session.changed.disconnect(self._on_changed)
            self._session.selection_changed.disconnect(self.update)
        self._session = session
        self._drag = None
        self._hover = None
        if session is not None:
            session.changed.connect(self._on_changed)
            session.selection_changed.connect(self.update)
        self._on_changed()

    def _on_changed(self) -> None:
        self._image = None
        self._index = None
        self._update_size()
        self.update()

    @property
    def preview(self) -> Preview:
        return self._preview

    def set_preview(self, preview: Preview) -> None:
        self._preview = preview
        self._image = None
        self.update()

    # -------------------------------------------------------------------- zoom

    @property
    def zoom(self) -> float:
        """Pixels for each unit of the drawing."""
        return self._zoom

    @property
    def fits(self) -> bool:
        return self._fit

    def real_zoom(self) -> float:
        """The zoom that shows the picture as large as it is on paper."""
        unit = 1.0 if self._session is None else self._session.edits.canvas.unit
        return self.logicalDpiX() / 72 * unit

    def set_zoom(self, zoom: float) -> None:
        self._fit = False
        self._set_zoom(zoom)

    def fit(self) -> None:
        self._fit = True
        self._update_size()

    def _set_zoom(self, zoom: float) -> None:
        zoom = min(MAX_ZOOM, max(MIN_ZOOM, zoom))
        if not math.isclose(zoom, self._zoom):
            self.finish_text(True)
            self._zoom = zoom
            self._image = None
        if self._session is not None:
            size = self._session.drawing.size * self._zoom
            self.setFixedSize(round(size.width()) + 2 * _MARGIN, round(size.height()) + 2 * _MARGIN)
        self.update()
        self.zoom_changed.emit()

    def _update_size(self) -> None:
        if self._session is None:
            return
        zoom = self._zoom
        area = self._scroll_area()
        if self._fit and area is not None:
            size = self._session.drawing.size
            view = area.viewport().size()
            zoom = min(
                (view.width() - 2 * _MARGIN) / size.width(),
                (view.height() - 2 * _MARGIN) / size.height(),
            )
        self._set_zoom(zoom)

    def _scroll_area(self) -> QScrollArea | None:
        parent = self.parentWidget()
        while parent is not None and not isinstance(parent, QScrollArea):
            parent = parent.parentWidget()
        return parent

    def view_resized(self) -> None:
        if self._fit:
            self._update_size()

    # --------------------------------------------------------------- coordinates

    def to_drawing(self, point: QPointF) -> QPointF:
        return (point - QPointF(_MARGIN, _MARGIN)) / self._zoom

    def from_drawing(self, point: QPointF) -> QPointF:
        return point * self._zoom + QPointF(_MARGIN, _MARGIN)

    def _fraction(self, point: QPointF) -> tuple[float, float]:
        size = self._session.drawing.size
        return point.x() / size.width(), point.y() / size.height()

    def view_center(self) -> tuple[float, float]:
        """The middle of what is in view, as a fraction of the picture."""
        area = self._scroll_area()
        if area is None or self._session is None:
            return 0.5, 0.5
        view = area.viewport()
        middle = self.mapFrom(view, view.rect().center())
        x, y = self._fraction(self.to_drawing(QPointF(middle)))
        return min(0.95, max(0.05, x)), min(0.95, max(0.05, y))

    # -------------------------------------------------------------------- picking

    def element_at(self, point: QPointF) -> MapElement | None:
        """The topmost element at a point in units of the drawing."""
        if self._session is None:
            return None
        reach = _CLICK_REACH / self._zoom
        if self._index is None:
            self._index = [(e, _bounds(e)) for e in self._session.drawing.elements]
        x, y = point.x(), point.y()
        for element, (left, top, right, bottom) in reversed(self._index):
            near = left - reach <= x <= right + reach and top - reach <= y <= bottom + reach
            if near and _is_hit(element, point, reach):
                return element
        return None

    def group_at(self, point: QPointF) -> str | None:
        element = self.element_at(point)
        return None if element is None else element.group

    # ------------------------------------------------------------------- painting

    def paintEvent(self, event: QPaintEvent) -> None:
        painter = QPainter(self)
        painter.fillRect(event.rect(), self.palette().color(QPalette.ColorRole.Window))
        session = self._session
        if session is None:
            painter.end()
            return
        drawing = session.original() if self._preview is Preview.ORIGINAL else session.drawing
        size = drawing.size * self._zoom
        page = QRectF(QPointF(_MARGIN, _MARGIN), size)
        edits = NO_EDITS if self._preview is Preview.ORIGINAL else session.edits
        drag = self._drag if self._drag is not None and self._drag.edits is not None else None
        dragged = frozenset(drag.groups) if drag is not None else frozenset()
        self._paint_page(painter, page, drawing, edits, dragged)
        part: MapDrawing | None = None
        if drag is not None:
            painter.save()
            painter.translate(_MARGIN, _MARGIN)
            painter.scale(self._zoom, self._zoom)
            part = session.part(dragged, drag.edits)
            paint_drawing(painter, part)
            painter.restore()
        if self._preview is not Preview.ORIGINAL:
            self._paint_marks(painter, part)
        painter.end()

    def _paint_page(
        self,
        painter: QPainter,
        page: QRectF,
        drawing: MapDrawing,
        edits: MapEdits,
        without: frozenset[str],
    ) -> None:
        painter.setPen(QPen(self.palette().color(QPalette.ColorRole.Mid), 1))
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawRect(page.adjusted(-0.5, -0.5, 0.5, 0.5))
        if edits.canvas.background == TRANSPARENT:
            _paint_checks(painter, page)
        if without:
            drawing = dataclasses.replace(
                drawing, elements=tuple(e for e in drawing.elements if e.group not in without)
            )
        ratio = self.devicePixelRatioF()
        width, height = math.ceil(page.width() * ratio), math.ceil(page.height() * ratio)
        key = (without or id(drawing), self._zoom, ratio, self._preview)
        if self._image is None or self._image_key != key:
            if width * height > _MAX_IMAGE and not without:
                self._image = None
                painter.save()
                painter.translate(page.topLeft())
                painter.scale(self._zoom, self._zoom)
                painter.fillRect(QRectF(QPointF(0, 0), drawing.size), drawing.background)
                paint_drawing(painter, drawing)
                painter.restore()
                return
            image = QImage(width, height, QImage.Format.Format_ARGB32_Premultiplied)
            image.setDevicePixelRatio(ratio)
            image.fill(drawing.background)
            inner = QPainter(image)
            inner.scale(self._zoom, self._zoom)
            paint_drawing(inner, drawing)
            inner.end()
            self._image = simulated(image, self._preview)
            self._image_key = key
        painter.drawImage(page.topLeft(), self._image)

    def _paint_marks(self, painter: QPainter, part: MapDrawing | None) -> None:
        """The outlines of what is selected and what is under the mouse, the handles of a
        note, and what a drag shows."""
        session = self._session
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.translate(_MARGIN, _MARGIN)
        selected = session.selected_groups()
        if self._hover is not None and self._hover not in selected and self._drag is None:
            self._outline(painter, {self._hover}, None, faint=True)
        if selected:
            self._outline(painter, selected, part, faint=False)
        handles = self._handles(self._drag.edits if part is not None else None)
        painter.setPen(QPen(QColor("#ffffff"), 1))
        painter.setBrush(_MARK)
        for point in handles:
            center = point * self._zoom
            painter.drawRect(
                QRectF(center.x() - _HANDLE, center.y() - _HANDLE, 2 * _HANDLE, 2 * _HANDLE)
            )
        drag = self._drag
        if drag is None:
            return
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.setPen(QPen(_GUIDE, 1, Qt.PenStyle.DashLine))
        for line in drag.guides:
            painter.drawLine(QLineF(line.p1() * self._zoom, line.p2() * self._zoom))
        if not drag.groups and drag.handle is None and drag.end is not None:
            band = QRectF(drag.start * self._zoom, drag.end * self._zoom).normalized()
            fill = QColor(_MARK)
            fill.setAlphaF(0.12)
            painter.setPen(QPen(_MARK, 1))
            painter.setBrush(fill)
            painter.drawRect(band)

    def _outline(
        self, painter: QPainter, groups: set[str], part: MapDrawing | None, *, faint: bool
    ) -> None:
        # White under blue, so that it shows on any colour.
        pens = (
            [QPen(_MARK, 1)]
            if faint
            else [QPen(QColor(255, 255, 255, 210), 3), QPen(_MARK, 1.5, Qt.PenStyle.DashLine)]
        )
        painter.setBrush(Qt.BrushStyle.NoBrush)
        drawing = part or self._session.drawing
        paths = []
        texts: dict[str, QRectF] = {}  # the runs of a text get one outline
        for element in drawing.elements:
            if element.group in groups:
                if isinstance(element, TextElement):
                    rect = tight_rect(element)
                    texts[element.group] = texts.get(element.group, rect).united(rect)
                    continue
                paths.append(_outline_of(element, self._zoom))
                if len(paths) >= _MAX_OUTLINES:
                    break
        for rect in texts.values():
            path = QPainterPath()
            path.addRect(
                QRectF(rect.topLeft() * self._zoom, rect.bottomRight() * self._zoom).adjusted(
                    -2, -1, 2, 1
                )
            )
            paths.append(path)
        for pen in pens:
            painter.setPen(pen)
            for path in paths:
                painter.drawPath(path)

    # ------------------------------------------------------------------- handles

    def _single_note(self) -> Note | None:
        session = self._session
        if session is None or len(session.selection) != 1 or session.scope is not Scope.ONE:
            return None
        return session.edits.note(session.selection[0])

    def _handles(self, edits: MapEdits | None = None) -> list[QPointF]:
        """The points a selected arrow or frame can be pulled by, in units of the drawing."""
        note = self._single_note()
        if note is not None and edits is not None:
            note = edits.note(note.group)
        if note is None or note.kind is NoteKind.TEXT:
            return []
        size = self._session.drawing.size
        (x0, y0), (x1, y1) = note.start, note.end
        corners = [(x0, y0), (x1, y1)]
        if note.kind is NoteKind.FRAME:
            corners += [(x0, y1), (x1, y0)]
        return [QPointF(x * size.width(), y * size.height()) for x, y in corners]

    def _handle_at(self, point: QPointF) -> int | None:
        reach = (_HANDLE + 3) / self._zoom
        for index, handle in enumerate(self._handles()):
            if abs(handle.x() - point.x()) <= reach and abs(handle.y() - point.y()) <= reach:
                return index
        return None

    def _pulled(self, handle: int, point: QPointF, *, straight: bool) -> MapEdits:
        """The edits with a handle of the selected note at another place."""
        note = self._single_note()
        x, y = self._fraction(point)
        (x0, y0), (x1, y1) = note.start, note.end
        if straight and note.kind is NoteKind.ARROW:
            fixed = note.end if handle == 0 else note.start
            x, y = _straightened(fixed, (x, y), self._session.drawing.size)
        # The corners in the order of _handles: start, end, then the two others.
        x0, x1 = (x, x1) if handle in (0, 2) else (x0, x)
        y0, y1 = (y, y1) if handle in (0, 3) else (y0, y)
        return self._session.edits.with_note(
            dataclasses.replace(note, start=(x0, y0), end=(x1, y1))
        )

    # --------------------------------------------------------------------- mouse

    def mousePressEvent(self, event: QMouseEvent) -> None:
        session = self._session
        if session is None or self._preview is Preview.ORIGINAL:
            return
        self.finish_text(True)
        self.setFocus(Qt.FocusReason.MouseFocusReason)
        point = self.to_drawing(event.position())
        modifiers = event.modifiers()
        add = bool(
            modifiers & (Qt.KeyboardModifier.ShiftModifier | Qt.KeyboardModifier.ControlModifier)
        )
        element = self.element_at(point)
        if event.button() != Qt.MouseButton.LeftButton:
            if element is not None and element.group not in session.selected_groups():
                session.select([element.group])
            return
        handle = self._handle_at(point)
        if handle is not None:
            note = self._single_note()
            self._drag = _Drag(point, (note.group,), handle)
            return
        if element is None:
            if not add:
                session.select([])
            self._drag = _Drag(point, add=add)
            return
        group = element.group
        if add:
            session.select([group], add=True)
            return
        if group not in session.selection:
            session.select([group])
        # Shapes stay where they are: only a text or an own note is picked up.
        if is_text(element) or session.edits.note(group) is not None:
            groups = (
                tuple(g for g in session.selection if session.is_movable(g))
                if session.scope is Scope.ONE
                else (group,)
            )
            self._drag = _Drag(point, groups)

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        session = self._session
        if session is None:
            return
        point = self.to_drawing(event.position())
        drag = self._drag
        if drag is None:
            self._set_hover(point)
            return
        far = (point - drag.start).manhattanLength() * self._zoom >= 3
        if not drag.moved and not far:
            return
        drag.moved = True
        drag.end = point
        if drag.handle is not None:
            straight = bool(event.modifiers() & Qt.KeyboardModifier.ShiftModifier)
            drag.edits = self._pulled(drag.handle, point, straight=straight)
        elif drag.groups:
            delta = point - drag.start
            drag.guides = ()
            if not event.modifiers() & Qt.KeyboardModifier.AltModifier:
                delta, drag.guides = self._snapped(drag.groups, delta)
            drag.end = drag.start + delta
            drag.edits = session.moved(drag.groups, delta.x(), delta.y())
        self.update()

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        drag, self._drag = self._drag, None
        session = self._session
        if session is None or drag is None or event.button() != Qt.MouseButton.LeftButton:
            return
        if drag.edits is not None:
            session.change(drag.edits, self.tr("Move"))
        elif drag.moved and not drag.groups and drag.end is not None:
            band = QRectF(drag.start, drag.end).normalized()
            found = [
                element.group
                for element in session.drawing.elements
                if band.contains(_rect(element))
            ]
            session.select(found, add=drag.add)
        self.update()

    def mouseDoubleClickEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton and self._session is not None:
            self._drag = None
            group = self.group_at(self.to_drawing(event.position()))
            if group is not None:
                self.edit_text(group)

    def wheelEvent(self, event: QWheelEvent) -> None:
        if event.modifiers() & Qt.KeyboardModifier.ControlModifier:
            self.zoom_by(1.15 ** (event.angleDelta().y() / 120), event.position())
            event.accept()
        else:
            super().wheelEvent(event)

    def zoom_by(self, factor: float, around: QPointF | None = None) -> None:
        """Zoom, keeping what is under the mouse where it is."""
        area = self._scroll_area()
        if around is None or area is None:
            self.set_zoom(self._zoom * factor)
            return
        place = self.to_drawing(around)
        in_view = self.mapTo(area.viewport(), around.toPoint())
        self.set_zoom(self._zoom * factor)
        there = self.from_drawing(place) - QPointF(in_view)
        area.horizontalScrollBar().setValue(round(there.x()))
        area.verticalScrollBar().setValue(round(there.y()))

    def leaveEvent(self, event: QEvent) -> None:
        self._hover = None
        self.hovered.emit("")
        self.update()
        super().leaveEvent(event)

    def contextMenuEvent(self, event: QContextMenuEvent) -> None:
        if self._session is not None and self._preview is not Preview.ORIGINAL:
            self.context_menu_requested.emit(event.globalPos())

    def _set_hover(self, point: QPointF) -> None:
        element = self.element_at(point)
        group = None if element is None else element.group
        if self._handle_at(point) is not None or (element is not None and is_text(element)):
            self.setCursor(Qt.CursorShape.SizeAllCursor)
        elif element is not None:
            self.setCursor(Qt.CursorShape.PointingHandCursor)
        else:
            self.unsetCursor()
        if group != self._hover:
            self._hover = group
            self.hovered.emit(group or "")
            self.update()

    def event(self, event: QEvent) -> bool:
        if event.type() == QEvent.Type.ToolTip and isinstance(event, QHelpEvent):
            group = self.group_at(self.to_drawing(QPointF(event.pos())))
            if group is None or self._session is None:
                QToolTip.hideText()
            else:
                QToolTip.showText(event.globalPos(), self._session.source.subject(group).name, self)
            return True
        if event.type() == QEvent.Type.KeyPress and isinstance(event, QKeyEvent):
            # Tab goes from thing to thing here, as long as there is a next one.
            if event.key() == Qt.Key.Key_Tab and self._step(1):
                return True
            if event.key() == Qt.Key.Key_Backtab and self._step(-1):
                return True
        return super().event(event)

    def _step(self, step: int) -> bool:
        session = self._session
        if session is None or self._editor is not None:
            return False
        groups = list(dict.fromkeys(element.group for element in session.drawing.elements))
        last = session.selection[-1] if session.selection else None
        if not groups or (last is not None and last == groups[-1 if step > 0 else 0]):
            session.select([])
            return False
        session.select_next(step)
        return True

    # ------------------------------------------------------------------- snapping

    def _snapped(
        self, groups: tuple[str, ...], delta: QPointF
    ) -> tuple[QPointF, tuple[QLineF, ...]]:
        """A move that lines up with the edges and middles of other texts close by, and
        the lines to show for it."""
        session = self._session
        own: QRectF | None = None
        for group in groups:
            rect = session.text_rect(group)
            if rect is not None:
                own = rect if own is None else own.united(rect)
        if own is None:
            return delta, ()
        own = own.translated(delta)
        size = session.drawing.size
        picked = set(groups)
        xs = [size.width() / 2]
        ys = [size.height() / 2]
        others: list[QRectF] = []
        for element in session.drawing.elements:
            # Not the names along an arc: they have no edges to line up with.
            if isinstance(element, TextElement) and element.group not in picked:
                rect = tight_rect(element)
                others.append(rect)
                xs += [rect.left(), rect.right(), rect.center().x()]
                ys.append(rect.center().y())
        reach = _SNAP_REACH / self._zoom
        dx, x = _closest((own.left(), own.right(), own.center().x()), xs, reach)
        dy, y = _closest((own.center().y(),), ys, reach)
        guides = []
        if x is not None:
            guides.append(QLineF(x, 0, x, size.height()))
        if y is not None:
            guides.append(QLineF(0, y, size.width(), y))
        return QPointF(delta.x() + dx, delta.y() + dy), tuple(guides)

    # ------------------------------------------------------------------- keyboard

    def keyPressEvent(self, event: QKeyEvent) -> None:
        session = self._session
        if session is None or self._preview is Preview.ORIGINAL:
            super().keyPressEvent(event)
            return
        key = event.key()
        step = _FAR_NUDGE if event.modifiers() & Qt.KeyboardModifier.ShiftModifier else _NUDGE
        moves = {
            Qt.Key.Key_Left: (-step, 0),
            Qt.Key.Key_Right: (step, 0),
            Qt.Key.Key_Up: (0, -step),
            Qt.Key.Key_Down: (0, step),
        }
        if key in moves and session.selection:
            session.nudge(*moves[key])
        elif key in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace):
            session.hide_selected()
        elif key == Qt.Key.Key_Escape and self._drag is not None:
            self._drag = None
            self.update()
        elif key == Qt.Key.Key_Escape and session.selection:
            session.select([])
        elif key in (Qt.Key.Key_Return, Qt.Key.Key_Enter, Qt.Key.Key_F2) and session.selection:
            self.edit_text(session.selection[0])
        else:
            super().keyPressEvent(event)

    # --------------------------------------------------------------- text in place

    @property
    def text_editor(self) -> RunEdit | None:
        return self._editor

    def edit_text(self, group: str) -> None:
        """Edit a text where it stands."""
        session = self._session
        if session is None:
            return
        self.finish_text(True)
        runs = session.runs(group)
        rect = session.text_rect(group)
        if runs is None or rect is None:
            return
        editor = RunEdit(self)
        element = next(e for e in session.drawing.elements if e.group == group and is_text(e))
        font = QFont(element.font)
        font.setBold(False)
        font.setItalic(False)
        font.setPixelSize(max(11, round(session.look_of(group).text_size * self._zoom)))
        editor.setFont(font)
        editor.fit_height()
        editor.set_runs(runs)
        editor.selectAll()
        center = self.from_drawing(rect.center())
        width = max(90, round(rect.width() * self._zoom) + 40)
        x = min(max(0, round(center.x() - width / 2)), max(0, self.width() - width))
        editor.setGeometry(x, round(center.y() - editor.height() / 2), width, editor.height())
        editor.finished.connect(self.finish_text)
        self._editor = editor
        self._edited_group = group
        editor.show()
        editor.setFocus()

    def finish_text(self, keep: bool) -> None:
        editor, self._editor = self._editor, None
        if editor is None:
            return
        had_focus = editor.hasFocus()
        runs = editor.runs()
        editor.hide()
        editor.deleteLater()
        session = self._session
        if keep and session is not None:
            if any(run.text.strip() for run in runs):
                session.set_text(self._edited_group, runs)
            elif session.edits.note(self._edited_group) is not None:
                session.select([self._edited_group])
                session.hide_selected()  # a note without a text is none
        if had_focus:
            self.setFocus()

    def add_text(self) -> None:
        """Add a text in the middle of what is in view, ready to be typed over."""
        if self._session is not None:
            self.edit_text(self._session.add_note(NoteKind.TEXT, self.view_center()))

    def add_note(self, kind: NoteKind) -> None:
        if self._session is not None:
            self._session.add_note(kind, self.view_center())
            self.setFocus()


class CanvasArea(QScrollArea):
    """The canvas with scroll bars; the picture stays in the middle."""

    def __init__(self, canvas: MapCanvas, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.canvas = canvas
        self.setWidget(canvas)
        self.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.setBackgroundRole(QPalette.ColorRole.Window)

    def resizeEvent(self, event: QResizeEvent) -> None:
        super().resizeEvent(event)
        self.canvas.view_resized()

    def sizeHint(self) -> QSize:
        return QSize(760, 600)


_MARK = QColor("#2a78d6")
_GUIDE = QColor("#d6336c")


# ----------------------------------------------------------------- geometry


def _rect(element: MapElement) -> QRectF:
    if is_text(element):
        return tight_rect(element)
    if isinstance(element, LineElement):
        return QRectF(element.line.p1(), element.line.p2()).normalized()
    if isinstance(element, PathElement):
        return element.path.boundingRect()
    return QRectF()


def _bounds(element: MapElement) -> tuple[float, float, float, float]:
    rect = _rect(element)
    return rect.left(), rect.top(), rect.right(), rect.bottom()


def _is_hit(element: MapElement, point: QPointF, reach: float) -> bool:
    if isinstance(element, TextElement):
        return True
    if isinstance(element, ArcTextElement):
        return arc_band(element).contains(point)
    if isinstance(element, LineElement):
        return _line_distance(element.line, point) <= max(reach, element.stroke_width / 2)
    if not isinstance(element, PathElement):
        return False
    if element.fill is not None and element.path.contains(point):
        return True
    if element.stroke is None:
        return False
    stroker = QPainterPathStroker()
    stroker.setWidth(max(2 * reach, element.stroke_width))
    return stroker.createStroke(element.path).contains(point)


def _line_distance(line: QLineF, point: QPointF) -> float:
    dx, dy = line.dx(), line.dy()
    length = dx * dx + dy * dy
    along = 0.0
    if length > 0:
        along = ((point.x() - line.x1()) * dx + (point.y() - line.y1()) * dy) / length
        along = min(1.0, max(0.0, along))
    nearest = line.pointAt(along)
    return math.hypot(point.x() - nearest.x(), point.y() - nearest.y())


def _outline_of(element: MapElement, zoom: float) -> QPainterPath:
    """What to draw around a shape or line, in pixels from the corner of the page."""
    path = QPainterPath()
    if isinstance(element, LineElement):
        path.moveTo(element.line.p1() * zoom)
        path.lineTo(element.line.p2() * zoom)
    elif isinstance(element, ArcTextElement):
        return QTransform.fromScale(zoom, zoom).map(arc_band(element))
    elif isinstance(element, PathElement):
        return QTransform.fromScale(zoom, zoom).map(element.path)
    return path


def _closest(
    own: tuple[float, ...], others: list[float], reach: float
) -> tuple[float, float | None]:
    """How far to move so that one of ``own`` meets one of ``others``, and where."""
    best: tuple[float, float] | None = None
    for mine in own:
        for other in others:
            distance = other - mine
            if abs(distance) <= reach and (best is None or abs(distance) < abs(best[0])):
                best = (distance, other)
    return best if best is not None else (0.0, None)


def _straightened(
    fixed: tuple[float, float], point: tuple[float, float], size
) -> tuple[float, float]:
    """A point moved so that its line to ``fixed`` runs in steps of 45 degrees."""
    dx = (point[0] - fixed[0]) * size.width()
    dy = (point[1] - fixed[1]) * size.height()
    angle = round(math.atan2(dy, dx) / (math.pi / 4)) * (math.pi / 4)
    length = math.hypot(dx, dy)
    return (
        fixed[0] + length * math.cos(angle) / size.width(),
        fixed[1] + length * math.sin(angle) / size.height(),
    )


def _paint_checks(painter: QPainter, page: QRectF) -> None:
    """The pattern that stands for nothing being there."""
    painter.fillRect(page, QColor("#ffffff"))
    gray = QColor("#e6e6e6")
    side = 8
    painter.save()
    painter.setClipRect(page)
    for row in range(math.ceil(page.height() / side)):
        for column in range(row % 2, math.ceil(page.width() / side), 2):
            painter.fillRect(
                QRectF(page.left() + column * side, page.top() + row * side, side, side), gray
            )
    painter.restore()
