"""How the work area arranges map A, sequence B and tools C for the window's width.

From :data:`WIDE_FROM` on, A and B stand side by side with C beside them. Narrower, as on
a laptop, A stands over B and C folds to a strip of tabs at the right edge, from which it
opens over the views. Kept without Qt so that the rule is tested on its own.
"""

from __future__ import annotations

from dataclasses import dataclass

WIDE_FROM = 1400
# A first start fills a screen at least this wide; a narrower one would start a desktop
# monitor in the laptop arrangement.
MAXIMIZE_FROM = 1600


@dataclass(frozen=True)
class Arrangement:
    side_by_side: bool  # A beside B; otherwise A over B
    tools_overlay: bool  # C as a strip that opens over A and B


def arrangement(width: int) -> Arrangement:
    wide = width >= WIDE_FROM
    return Arrangement(side_by_side=wide, tools_overlay=not wide)
