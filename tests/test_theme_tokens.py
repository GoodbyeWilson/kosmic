"""The stylesheet keeps to the design tokens (ADR-020 section 4) and to the
roles the code uses: no rule without a user, no role without a rule."""
from __future__ import annotations

import os
import re
from pathlib import Path

import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

ROOT = Path(__file__).resolve().parents[1]
THEME = (ROOT / "kosmic" / "gui" / "shared" / "theme.py").read_text(encoding="utf-8")


def _code() -> str:
    files = [p for p in (ROOT / "kosmic").rglob("*.py") if p.name != "theme.py"]
    return "\n".join(p.read_text(encoding="utf-8", errors="replace")
                     for p in files + [ROOT / "main.py"])


CODE = _code()
# Roles built at run time from a prefix, e.g. f"status_{state}".
DYNAMIC = set(re.findall(r'f["\']([a-z_]+_)\{', CODE))


def _used(name: str) -> bool:
    if re.search(r'["\']%s["\']' % re.escape(name), CODE):
        return True
    return any(name.startswith(pre) for pre in DYNAMIC)


def test_every_role_rule_is_used():
    roles = set(re.findall(r'role="([a-z_0-9]+)"', THEME))
    assert sorted(r for r in roles if not _used(r)) == []


def test_every_role_set_in_code_has_a_rule():
    rules = set(re.findall(r'role="([a-z_0-9]+)"', THEME))
    set_in_code = set(re.findall(
        r'setProperty\(\s*["\']role["\']\s*,\s*["\']([a-z_0-9]+)["\']', CODE))
    assert sorted(set_in_code - rules) == []


def test_radii_come_from_the_tokens():
    """A literal radius is only allowed where it is half the element's
    height (pills and circles)."""
    pills = re.compile(r'QScrollBar|QRadioButton::indicator|active_badge|role="tag"|'
                       r'thin_scroll|QProgressBar|step_badge|stage_badge|chip_|cell_chip|'
                       r'filter_chip')
    selector, offenders = "", []
    for line in THEME.splitlines():
        st = line.strip()
        if line.startswith("    ") and not line.startswith("        ") and st.endswith("{{"):
            selector = st
        if re.search(r"border-radius: \d+px", line) and not pills.search(selector):
            offenders.append(selector)
    assert offenders == []


def test_no_menu_bar_rules_remain():
    assert "QMenuBar" not in THEME


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def test_table_rows_are_the_token_height(app):
    from PyQt6.QtWidgets import QTableWidget
    from kosmic.gui.shared import tokens
    from kosmic.gui.shared.style import KosmicStyle
    style = KosmicStyle()
    table = QTableWidget(3, 2)
    table.setStyle(style)
    header = table.verticalHeader()
    header.setStyle(style)
    header.resetDefaultSectionSize()            # re-read from the style
    assert header.defaultSectionSize() == tokens.ROW_HEIGHT
    assert table.rowHeight(0) == tokens.ROW_HEIGHT


def test_the_stylesheet_builds_with_tokens(app):
    from kosmic.gui.shared import tokens
    from kosmic.gui.shared.theme import get_stylesheet
    qss = get_stylesheet()
    assert "{T." not in qss                     # every token was substituted
    assert f"min-height: {tokens.CONTROL_HEIGHT - 2}px" in qss
    assert 'QTabBar::tab:selected' in qss and 'QPushButton[role="primary"]' in qss


@pytest.mark.parametrize("mode", ["dark", "light"])
def test_buttons_do_not_take_the_card_colour(app, mode):
    """A secondary button on a card must still read as a button: its own
    fill and a border that differs from the card's."""
    from kosmic.gui.shared.theme import DARK_COLORS, LIGHT_COLORS
    c = DARK_COLORS if mode == "dark" else LIGHT_COLORS
    assert c['button_bg'] != c['bg_card']
    assert c['button_border'] != c['border']
    qss = THEME
    assert "background-color: {c['button_bg']}" in qss
    assert "border: 1px solid {c['button_border']}" in qss
