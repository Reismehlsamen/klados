"""How the check of primers on the whole template is put into words, short for a table
cell and in full for a details pane (core/analysis/primer_check.py does the work)."""

from __future__ import annotations

from PySide6.QtCore import QCoreApplication, QLocale

from core.analysis.primer import BindingSite, Conditions
from core.analysis.primer_check import PairCheck, Product, SiteCheck
from gui.primer_style import tm_text

# Details list at most this many sites or products of each kind.
SHOWN = 8


def _tr(text: str) -> str:
    return QCoreApplication.translate("PrimerCheck", text)


def _count(value: int) -> str:
    return QLocale().toString(value)


def site_summary(check: SiteCheck) -> str:
    """One primer, in a few words: 'binds once', 'not at its place', '2 other sites'."""
    if check.intended is None and not check.sites:
        return _tr("binds nowhere")
    if check.intended is None:
        return _tr("not at its place, {0} other sites").format(_count(len(check.sites)))
    if not check.off_targets:
        return _tr("binds once")
    more = "+" if check.truncated else ""
    return _tr("{0}{1} other sites").format(_count(len(check.off_targets)), more)


def pair_summary(check: PairCheck) -> str:
    """A pair, in a few words, for a table cell."""
    if check.is_specific:
        return _tr("binds once, one product")
    parts = []
    for side, single in ((_tr("F"), check.forward), (_tr("R"), check.reverse)):
        if not single.is_specific:
            parts.append(f"{side}: {site_summary(single)}")
    if check.unintended_count:
        parts.append(_tr("{0} other products").format(_count(check.unintended_count)))
    return "; ".join(parts)


def site_line(site: BindingSite, conditions: Conditions | None) -> str:
    """Where a site lies, how much of the primer anneals and how well."""
    text = _tr("{0}: {1} nt annealed").format(site.location.to_insdc(), len(site.annealed))
    if site.mismatches:
        text += _tr(", {0} mismatches").format(len(site.mismatches))
    tm = site.annealed_tm(conditions)
    if tm is not None:
        text += _tr(", Tm {0}").format(tm_text(tm))
    return text


def product_line(product: Product, names: tuple[str, str]) -> str:
    return _tr("{0} bp at {1}, {2} with {3}").format(
        _count(product.size),
        product.location.to_insdc(),
        names[product.forward],
        names[product.reverse],
    )


def site_lines(check: SiteCheck, conditions: Conditions | None, name: str = "") -> list[str]:
    """The sites of one primer, intended first, for a details pane."""
    title = name or _tr("Primer")
    lines = [f"{title}: {site_summary(check)}"]
    if check.intended is not None:
        lines.append("    " + _tr("intended {0}").format(site_line(check.intended, conditions)))
    for site in check.off_targets[:SHOWN]:
        lines.append("    " + _tr("also {0}").format(site_line(site, conditions)))
    hidden = len(check.off_targets) - SHOWN
    if hidden > 0:
        lines.append("    " + _tr("and {0} more").format(_count(hidden)))
    return lines


def pair_lines(
    check: PairCheck,
    conditions: Conditions | None,
    names: tuple[str, str] = ("", ""),
) -> list[str]:
    """Sites of both primers and the products they make, for a details pane."""
    names = (names[0] or _tr("forward primer"), names[1] or _tr("reverse primer"))
    lines = site_lines(check.forward, conditions, names[0])
    lines += site_lines(check.reverse, conditions, names[1])
    if check.has_intended_product and not check.unintended_count:
        lines.append(_tr("Products: only the intended one."))
    elif check.unintended_count:
        lines.append(_tr("Other products:"))
        for product in check.unintended[:SHOWN]:
            lines.append("    " + product_line(product, names))
        hidden = check.unintended_count - min(SHOWN, len(check.unintended))
        if hidden > 0:
            lines.append("    " + _tr("and {0} more").format(_count(hidden)))
    else:
        lines.append(_tr("Products: none."))
    return lines


def check_note() -> str:
    """What the check does and does not say, for under a table."""
    return _tr(
        "Checked on the whole sequence with the binding rules of Edit → Settings → "
        "Primers (a paired 3' end, few mismatches, both strands). Other products are "
        "counted up to 10 kb. A site is a warning: whether it primes depends on the "
        "annealing temperature."
    )
