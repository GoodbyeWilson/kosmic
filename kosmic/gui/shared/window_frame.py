# One bar at the top of the main window on Windows: the top bar takes the
# place of the Windows title bar.
#
# The window keeps its native frame styles (WS_CAPTION, WS_THICKFRAME), so
# Windows still drags, snaps, resizes, maximises on double-click, animates
# and draws the shadow; WM_NCCALCSIZE gives the whole window to the client
# area, and WM_NCHITTEST tells Windows which parts of it are the resize
# edges and which are the title bar (the top bar's empty space).
from __future__ import annotations

import ctypes
import sys
from ctypes import wintypes

from PyQt6.QtGui import QCursor, QGuiApplication
from PyQt6.QtWidgets import QWidget

_WM_NCCALCSIZE = 0x0083
_WM_NCHITTEST = 0x0084

_HTCLIENT, _HTCAPTION = 1, 2
_HTLEFT, _HTRIGHT, _HTTOP, _HTTOPLEFT, _HTTOPRIGHT = 10, 11, 12, 13, 14
_HTBOTTOM, _HTBOTTOMLEFT, _HTBOTTOMRIGHT = 15, 16, 17

_GWL_STYLE = -16
_WS_FRAME = (0x00C00000      # WS_CAPTION
             | 0x00040000    # WS_THICKFRAME
             | 0x00080000    # WS_SYSMENU
             | 0x00020000    # WS_MINIMIZEBOX
             | 0x00010000)   # WS_MAXIMIZEBOX
_SWP_FRAME_ONLY = 0x0001 | 0x0002 | 0x0004 | 0x0010 | 0x0020  # no size/move/z/activate; frame changed

_SM_CXSIZEFRAME, _SM_CYSIZEFRAME, _SM_CXPADDEDBORDER = 32, 33, 92
_DWMWA_WINDOW_CORNER_PREFERENCE, _DWMWCP_ROUND = 33, 2
_ABM_GETSTATE, _ABS_AUTOHIDE = 0x4, 0x1

RESIZE_BORDER = 6   # logical px inside the window edge that resize it


class _MARGINS(ctypes.Structure):
    _fields_ = [("left", ctypes.c_int), ("right", ctypes.c_int),
                ("top", ctypes.c_int), ("bottom", ctypes.c_int)]


class _NCCALCSIZE_PARAMS(ctypes.Structure):
    _fields_ = [("rgrc", wintypes.RECT * 3), ("lppos", ctypes.c_void_p)]


class _APPBARDATA(ctypes.Structure):
    _fields_ = [("cbSize", wintypes.DWORD), ("hWnd", wintypes.HWND),
                ("uCallbackMessage", wintypes.UINT), ("uEdge", wintypes.UINT),
                ("rc", wintypes.RECT), ("lParam", wintypes.LPARAM)]


def supported() -> bool:
    """Only on Windows' own platform plugin (not offscreen, as in tests)."""
    return sys.platform == "win32" and QGuiApplication.platformName() == "windows"


class WindowsFrame:
    """Merges the Windows title bar into ``title_bar``, a widget at the top
    of ``window``. Call ``native_event`` from ``window.nativeEvent``.

    ``window`` must have been given ``FramelessWindowHint`` before it had
    any children: changing the flags later recreates the native window,
    which crashes Qt."""

    def __init__(self, window: QWidget, title_bar: QWidget):
        self._window = window
        self._title_bar = title_bar
        u = self._user32 = ctypes.windll.user32
        HWND, INT, UINT = wintypes.HWND, ctypes.c_int, wintypes.UINT
        u.GetWindowLongPtrW.restype = ctypes.c_ssize_t
        u.GetWindowLongPtrW.argtypes = [HWND, INT]
        u.SetWindowLongPtrW.restype = ctypes.c_ssize_t
        u.SetWindowLongPtrW.argtypes = [HWND, INT, ctypes.c_ssize_t]
        u.SetWindowPos.argtypes = [HWND, HWND, INT, INT, INT, INT, UINT]
        u.IsZoomed.argtypes = [HWND]
        u.GetDpiForWindow.argtypes = [HWND]
        u.GetDpiForWindow.restype = UINT
        u.GetSystemMetricsForDpi.argtypes = [INT, UINT]
        hwnd = int(window.winId())
        style = u.GetWindowLongPtrW(hwnd, _GWL_STYLE)
        u.SetWindowLongPtrW(hwnd, _GWL_STYLE, style | _WS_FRAME)
        u.SetWindowPos(hwnd, None, 0, 0, 0, 0, _SWP_FRAME_ONLY)
        try:
            dwm = ctypes.windll.dwmapi
            dwm.DwmExtendFrameIntoClientArea.argtypes = [HWND, ctypes.c_void_p]
            dwm.DwmSetWindowAttribute.argtypes = [HWND, wintypes.DWORD,
                                                  ctypes.c_void_p, wintypes.DWORD]
            # The native shadow, and round corners on Windows 11.
            dwm.DwmExtendFrameIntoClientArea(hwnd, ctypes.byref(_MARGINS(-1, -1, -1, -1)))
            pref = ctypes.c_int(_DWMWCP_ROUND)
            dwm.DwmSetWindowAttribute(hwnd, _DWMWA_WINDOW_CORNER_PREFERENCE,
                                      ctypes.byref(pref), ctypes.sizeof(pref))
        except OSError:
            pass

    def native_event(self, message) -> tuple[bool, int] | None:
        msg = wintypes.MSG.from_address(int(message))
        if msg.message == _WM_NCCALCSIZE:
            return self._calc_size(msg)
        if msg.message == _WM_NCHITTEST:
            return True, self.hit_test()
        return None

    def _calc_size(self, msg) -> tuple[bool, int]:
        """The whole window is client area. A maximised window would
        otherwise hang its invisible resize border off the screen."""
        if msg.wParam and self._user32.IsZoomed(msg.hWnd):
            rect = _NCCALCSIZE_PARAMS.from_address(msg.lParam).rgrc[0]
            dpi = self._user32.GetDpiForWindow(msg.hWnd)
            pad = self._user32.GetSystemMetricsForDpi(_SM_CXPADDEDBORDER, dpi)
            fx = self._user32.GetSystemMetricsForDpi(_SM_CXSIZEFRAME, dpi) + pad
            fy = self._user32.GetSystemMetricsForDpi(_SM_CYSIZEFRAME, dpi) + pad
            rect.left += fx
            rect.right -= fx
            rect.top += fy
            rect.bottom -= fy
            if self._taskbar_autohides():
                rect.bottom -= 2     # leave a sliver so the taskbar can appear
        return True, 0

    @staticmethod
    def _taskbar_autohides() -> bool:
        data = _APPBARDATA(cbSize=ctypes.sizeof(_APPBARDATA))
        return bool(ctypes.windll.shell32.SHAppBarMessage(
            _ABM_GETSTATE, ctypes.byref(data)) & _ABS_AUTOHIDE)

    def hit_test(self, global_pos=None) -> int:
        """What Windows should treat the point as: a resize edge, the title
        bar (the top bar's empty space), or ordinary client area."""
        win = self._window
        pos = win.mapFromGlobal(global_pos if global_pos is not None else QCursor.pos())
        x, y, w, h = pos.x(), pos.y(), win.width(), win.height()
        if not (win.isMaximized() or win.isFullScreen()):
            b = RESIZE_BORDER
            left, right, top, bottom = x < b, x >= w - b, y < b, y >= h - b
            if top and left:
                return _HTTOPLEFT
            if top and right:
                return _HTTOPRIGHT
            if bottom and left:
                return _HTBOTTOMLEFT
            if bottom and right:
                return _HTBOTTOMRIGHT
            if left:
                return _HTLEFT
            if right:
                return _HTRIGHT
            if top:
                return _HTTOP
            if bottom:
                return _HTBOTTOM
        bar = self._title_bar
        bar_pos = bar.mapFrom(win, pos)
        if bar.rect().contains(bar_pos) and bar.childAt(bar_pos) is None:
            return _HTCAPTION
        return _HTCLIENT
