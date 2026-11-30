# Design tokens (ADR-020 section 4): the only spacing, radius, height and
# type values the interface uses. The stylesheet (theme.py), the page bases
# and the application style read them; a value that is not here should not
# appear in a layout.
from __future__ import annotations

# Spacing, px. Margins, paddings and gaps use these and nothing else.
SPACE_XS = 4
SPACE_SM = 8
SPACE_MD = 12
SPACE_LG = 16
SPACE_XL = 24
SPACING = (SPACE_XS, SPACE_SM, SPACE_MD, SPACE_LG, SPACE_XL)

# Corner radii, px. Small: inputs, chips, check boxes. Medium: buttons, tabs,
# group boxes. Large: cards and panels. A pill or circle (status chips,
# badges, radio buttons) is rounded by half its own height instead.
RADIUS_SM = 4
RADIUS_MD = 6
RADIUS_LG = 8

# Heights, px. Buttons, line edits, combo and spin boxes are CONTROL_HEIGHT
# tall; table rows are ROW_HEIGHT.
CONTROL_HEIGHT = 32
ROW_HEIGHT = 28

# The active tab's underline, px.
TAB_UNDERLINE = 2

# Type: four roles, as source sizes on theme._FONT_LADDER_PX (which maps
# them to the rendered sizes and applies UI_FONT_SCALE).
FONT_CAPTION = 11       # captions, hints, table headers
FONT_BODY = 13          # body text, controls, tables
FONT_SECTION = 15       # section and card titles
FONT_PAGE_TITLE = 21    # page titles
