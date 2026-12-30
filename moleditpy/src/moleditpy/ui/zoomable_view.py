#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MoleditPy — A Python-based molecular editing software

Author: Hiromichi Yokoyama
License: LGPL-3.0-or-later
Repo: https://github.com/HiroYokoyama/python_molecular_editor
DOI: 10.5281/zenodo.17268532
"""

from __future__ import annotations

from typing import Optional, cast

from PySide6.QtCore import QEvent, QPointF, Qt, QTimer
from PySide6.QtGui import QMouseEvent, QWheelEvent, QNativeGestureEvent
from PySide6.QtWidgets import QGraphicsScene, QGraphicsView, QWidget


# Zoom bounds shared by Ctrl+wheel and trackpad pinch.
MIN_SCALE, MAX_SCALE = 0.05, 20.0


class ZoomableView(QGraphicsView):
    """QGraphicsView with zoom functionality via mouse wheel and panning via middle button or Shift+left drag"""

    def __init__(self, scene: QGraphicsScene, parent: Optional[QWidget] = None) -> None:
        """Initialize interactive zoomable and pannable QGraphicsView."""
        super().__init__(scene, parent)
        self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setResizeAnchor(QGraphicsView.ViewportAnchor.AnchorViewCenter)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.setDragMode(QGraphicsView.DragMode.NoDrag)

        self.main_window = parent
        self.setAcceptDrops(False)

        self._is_panning = False
        self._pan_start_pos = QPointF()
        self._pan_start_scroll_h = 0
        self._pan_start_scroll_v = 0

        # Coalesces re-indexing to once per zoom gesture; doing it per wheel
        # tick dirties every item and costs ~40x the zoom step on a large
        # structure.
        self._geometry_timer = QTimer(self)
        self._geometry_timer.setSingleShot(True)
        self._geometry_timer.setInterval(50)
        self._geometry_timer.timeout.connect(self._invalidate_item_geometry)

    def wheelEvent(self, event: Optional[QWheelEvent]) -> None:
        """Event handler for mouse wheel rotation"""
        if event is None:
            return
        if event.modifiers() & Qt.KeyboardModifier.ControlModifier:
            zoom_in_factor = 1.1
            zoom_out_factor = 1 / zoom_in_factor

            transform = self.transform()
            current_scale = transform.m11()

            delta_y = event.angleDelta().y()
            if delta_y > 0:
                if MAX_SCALE > current_scale:
                    self.scale(zoom_in_factor, zoom_in_factor)
            elif delta_y < 0:  # 0: a sideways scroll
                if MIN_SCALE < current_scale:
                    self.scale(zoom_out_factor, zoom_out_factor)

            event.accept()
        else:
            super().wheelEvent(event)

    def mousePressEvent(self, event: Optional[QMouseEvent]) -> None:
        """Start panning (view movement) mode if middle button or Shift+left button is pressed"""
        if event is None:
            return
        is_middle_button = event.button() == Qt.MouseButton.MiddleButton
        is_shift_left_button = (
            event.button() == Qt.MouseButton.LeftButton
            and event.modifiers() & Qt.KeyboardModifier.ShiftModifier
        )

        if is_middle_button or is_shift_left_button:
            self._is_panning = True
            self._pan_start_pos = QPointF(
                event.pos()
            )  # Record start point in viewport coordinates
            # Record current scrollbar values
            self._pan_start_scroll_h = self.horizontalScrollBar().value()  # type: ignore[union-attr]
            self._pan_start_scroll_v = self.verticalScrollBar().value()  # type: ignore[union-attr]
            self.setCursor(Qt.CursorShape.ClosedHandCursor)
            event.accept()
        else:
            super().mousePressEvent(event)

    def mouseMoveEvent(self, event: Optional[QMouseEvent]) -> None:
        """Handle view movement by updating scrollbars during panning"""
        if event is None:
            return
        if self._is_panning:
            delta = (
                QPointF(event.pos()) - self._pan_start_pos
            )  # Calculate mouse movement delta
            # Update scroll position by subtracting movement delta from start position
            self.horizontalScrollBar().setValue(  # type: ignore[union-attr]
                int(self._pan_start_scroll_h - delta.x())
            )
            self.verticalScrollBar().setValue(int(self._pan_start_scroll_v - delta.y()))  # type: ignore[union-attr]
            event.accept()
        else:
            super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event: Optional[QMouseEvent]) -> None:
        """End panning mode and restore cursor when the relevant button is released"""
        if event is None:
            return
        # Check if the middle or left button used for panning was released
        is_middle_button_release = event.button() == Qt.MouseButton.MiddleButton  # type: ignore[union-attr]
        is_left_button_release = event.button() == Qt.MouseButton.LeftButton  # type: ignore[union-attr]

        if self._is_panning and (is_middle_button_release or is_left_button_release):
            self._is_panning = False
            # Restore cursor based on the current scene mode
            current_mode = getattr(self.scene(), "mode", "select")
            if current_mode == "select":
                self.setCursor(Qt.CursorShape.ArrowCursor)
            elif current_mode.startswith(("atom", "bond", "template", "chain")):
                self.setCursor(Qt.CursorShape.CrossCursor)
            elif current_mode.startswith(("charge", "radical", "rs_label")):
                self.setCursor(Qt.CursorShape.CrossCursor)
            else:
                self.setCursor(Qt.CursorShape.ArrowCursor)
            event.accept()  # type: ignore[union-attr]
        else:
            super().mouseReleaseEvent(event)

    def _invalidate_item_geometry(self) -> None:
        """Re-index items: their pixel-sized hit geometry changes with zoom."""
        scene = self.scene()
        if scene is None:
            return
        for item in scene.items():
            # A wrapper deleted mid-iteration (scene teardown) raises.
            try:
                item.prepareGeometryChange()
            except RuntimeError:
                continue

    def scale(self, sx: float, sy: float) -> None:
        """Scale the view, then re-index items once the gesture settles."""
        super().scale(sx, sy)
        self._geometry_timer.start()

    def resetTransform(self) -> None:
        """Reset the view transform and re-index items for the new scale."""
        super().resetTransform()
        self._geometry_timer.start()

    def viewportEvent(self, event: Optional[QEvent]) -> bool:
        """Handle native gestures (like pinch zoom on trackpads)"""
        if event is None:
            return False
        if event.type() == QEvent.Type.NativeGesture:
            gesture = cast(QNativeGestureEvent, event)
            # Detect pinch zoom gestures
            if gesture.gestureType() == Qt.NativeGestureType.ZoomNativeGesture:
                # gesture.value() returns the scale factor delta
                # (positive for zoom-in, negative for zoom-out)
                factor = 1.0 + gesture.value()

                # Keep the result within the wheel-zoom bounds; a delta below
                # -1 would otherwise give a negative factor and flip the view.
                current = self.transform().m11()
                target = min(MAX_SCALE, max(MIN_SCALE, current * factor))
                if current > 0 and target != current:
                    factor = target / current
                    self.scale(factor, factor)
                return True

        return super().viewportEvent(event)
