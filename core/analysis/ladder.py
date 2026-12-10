"""Size ladders: DNA fragments of known length that run next to the samples on a gel.

Two kinds of ladders come with the program, both written to
``core/analysis/data/ladders.json`` by ``tools/build_ladder_data.py``:

- The classic digest markers: a phage or plasmid of public sequence, cut completely with
  one or two enzymes (lambda DNA cut with HindIII, phiX174 cut with HaeIII ...). Their
  band sizes are not typed in from a table. The script computes them from the GenBank
  records with this program's own digest and checks them against Biopython.
- The DNA ladders of New England Biolabs. They are made from plasmids that are not
  public, so their bands cannot be computed: sizes and masses are those of the tables on
  the product pages, typed into the script.

How bright a band is follows from how much DNA it holds. A ladder may give the mass of
each band (``masses``). In a complete digest every fragment occurs once per molecule, so
the mass of a band grows with the length of its fragment (``equimolar``). For a ladder
with neither, all bands count the same.

Users add their own ladders, for example the one in their fridge, by typing in its band
sizes. All ladders of a user live in one UTF-8 JSON file of the same format::

    {
      "format": "klados-ladders",
      "version": 1,
      "source": "",
      "ladders": [
        {"name": "Our 1 kb ladder", "description": "", "equimolar": false,
         "sizes": [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500]}
      ]
    }

Which ladder a gel shows by default depends on the fragments on it (``LadderDefaults``):
one ladder for small fragments, one for large ones, and both if the gel has both.
"""

from __future__ import annotations

import json
import re
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from functools import cache
from importlib import resources
from pathlib import Path

from core.io.formats import SequenceFileError
from core.io.writer import write_text_atomically

FORMAT_TAG = "klados-ladders"
# The name before 04.12.2026 (the program was called Virga): files written then are still read.
_LEGACY_FORMAT_TAG = "virga-ladders"
FORMAT_VERSION = 1


class LadderError(ValueError):
    """A ladder is not valid, or the ladder file cannot be read or written."""


@dataclass(frozen=True, slots=True)
class Ladder:
    """A set of fragments of known length.

    ``sizes`` are in base pairs, longest first; a size occurs twice if two fragments
    share it. ``masses``, if given, holds the amount of DNA of each fragment in the same
    order, in any unit. ``description`` says what the ladder is made of and where the
    numbers come from.
    """

    name: str
    sizes: tuple[int, ...]
    description: str = ""
    equimolar: bool = False
    masses: tuple[float, ...] = ()

    def __post_init__(self) -> None:
        if not self.name.strip():
            raise LadderError("a ladder needs a name")
        try:
            sizes = [int(size) for size in self.sizes]
            masses = [float(mass) for mass in self.masses]
        except (TypeError, ValueError) as exc:
            raise LadderError(f"{self.name}: sizes and masses must be numbers") from exc
        if not sizes or min(sizes) <= 0:
            raise LadderError(f"{self.name}: a ladder needs fragments of at least 1 bp")
        if masses and (len(masses) != len(sizes) or min(masses) <= 0):
            raise LadderError(f"{self.name}: every fragment needs a mass above zero")
        # Longest first; the masses stay with their fragments.
        order = sorted(range(len(sizes)), key=lambda index: (-sizes[index], index))
        object.__setattr__(self, "name", self.name.strip())
        object.__setattr__(self, "sizes", tuple(sizes[index] for index in order))
        object.__setattr__(
            self, "masses", tuple(masses[index] for index in order) if masses else ()
        )

    def amounts(self) -> tuple[float, ...]:
        """How much DNA each band holds, relative to the heaviest band (0 to 1]."""
        if self.masses:
            heaviest = max(self.masses)
            return tuple(mass / heaviest for mass in self.masses)
        if not self.equimolar:
            return (1.0,) * len(self.sizes)
        return tuple(size / self.sizes[0] for size in self.sizes)


@dataclass(frozen=True, slots=True)
class LadderDefaults:
    """Which ladders a gel shows unless the user picks one: by the size of the fragments.

    ``small`` names the ladder for fragments shorter than ``boundary`` base pairs,
    ``large`` the one for all others; ``None`` stands for no ladder.
    """

    small: str | None = None
    large: str | None = None
    boundary: int = 1000

    def __post_init__(self) -> None:
        if self.boundary < 1:
            raise LadderError("the boundary between small and large fragments is at least 1 bp")

    def ladders_for(self, sizes: Iterable[int]) -> list[str]:
        """The names of the ladders to show next to fragments of these sizes.

        The ladder for large fragments comes first. A gel with fragments on both sides
        of the boundary gets both ladders, one with none at all the one for large
        fragments. A ladder named for both kinds is listed once.
        """
        sizes = list(sizes)
        wanted = []
        if not sizes or any(size >= self.boundary for size in sizes):
            wanted.append(self.large)
        if any(size < self.boundary for size in sizes):
            wanted.append(self.small)
        names: list[str] = []
        for name in wanted:
            if name and name not in names:
                names.append(name)
        return names


# Which ladders a gel shows: chosen by the defaults from the fragments on it, none, or
# one picked by name ("ladder:" followed by the name).
LADDER_AUTOMATIC = "auto"
LADDER_NONE = "none"
_LADDER_PREFIX = "ladder:"


def ladder_key(name: str) -> str:
    """The ladder choice that stands for the ladder of this name."""
    return _LADDER_PREFIX + name


def chosen_ladder_names(choice: str, sizes: Iterable[int], defaults: LadderDefaults) -> list[str]:
    """The names of the ladders a gel shows for a choice (``LADDER_AUTOMATIC``,
    ``LADDER_NONE`` or :func:`ladder_key`) and the fragment sizes on it."""
    if choice == LADDER_NONE:
        return []
    if choice.startswith(_LADDER_PREFIX):
        return [choice[len(_LADDER_PREFIX) :]]
    return defaults.ladders_for(sizes)


def ladders_to_json(ladders: Iterable[Ladder], source: str = "") -> str:
    data = {
        "format": FORMAT_TAG,
        "version": FORMAT_VERSION,
        "source": source,
        "ladders": [
            {
                "name": ladder.name,
                "description": ladder.description,
                "equimolar": ladder.equimolar,
                "sizes": list(ladder.sizes),
                **({"masses": list(ladder.masses)} if ladder.masses else {}),
            }
            for ladder in ladders
        ],
    }
    return json.dumps(data, indent=1, ensure_ascii=False) + "\n"


def ladders_from_json(text: str, what: str = "ladder data") -> tuple[Ladder, ...]:
    """Read ladders written by :func:`ladders_to_json`. Raises ``LadderError``."""
    try:
        data = json.loads(text)
        if not isinstance(data, dict) or data.get("format") not in (
            FORMAT_TAG,
            _LEGACY_FORMAT_TAG,
        ):
            raise LadderError(f"{what} is not a ladder file")
        if data.get("version") != FORMAT_VERSION:
            raise LadderError(
                f"{what} has version {data.get('version')!r}; this program reads version "
                f"{FORMAT_VERSION}"
            )
        ladders = tuple(
            Ladder(
                name=item["name"],
                sizes=tuple(item["sizes"]),
                description=item.get("description", ""),
                equimolar=bool(item.get("equimolar", False)),
                masses=tuple(item.get("masses", ())),
            )
            for item in data["ladders"]
        )
    except (AttributeError, KeyError, TypeError, ValueError) as exc:
        if isinstance(exc, LadderError):
            raise
        raise LadderError(f"{what} cannot be read: {exc}") from exc
    names = [ladder.name.casefold() for ladder in ladders]
    if len(set(names)) != len(names):
        raise LadderError(f"{what} holds two ladders of the same name")
    return ladders


_SIZE = re.compile(r"(\d+)(?:[.,](\d+))?\s*(kb|bp)?(?![A-Za-z0-9])", re.IGNORECASE)
_SEPARATORS = " \t\r\n,;"


def parse_sizes(text: str) -> tuple[int, ...]:
    """Band sizes as a user types them: ``10000 8000 6000`` or ``1.5 kb, 1 kb, 500 bp``.

    Sizes are separated by spaces, line breaks, semicolons, or commas followed by a
    space. A number is in base pairs unless ``kb`` follows it. Only a number in kb may
    have decimals (``1.5 kb`` or ``1,5 kb``); ``1,500`` and ``10.000`` are refused
    rather than guessed at, because they read differently in different countries.

    Returns:
        The sizes in base pairs, longest first.

    Raises:
        LadderError: if something is not a size, or there is none.
    """
    sizes = []
    position = 0
    for match in _SIZE.finditer(text):
        _only_separators(text[position : match.start()])
        position = match.end()
        whole, fraction, unit = match.groups()
        if (unit or "").lower() == "kb":
            size = round(float(f"{whole}.{fraction or 0}") * 1000)
        elif fraction is None:
            size = int(whole)
        else:
            raise LadderError(
                f"{match.group(0).strip()!r}: write base pairs as plain whole numbers "
                "separated by spaces, or give the size in kb"
            )
        if size <= 0:
            raise LadderError("a fragment has at least 1 bp")
        sizes.append(size)
    _only_separators(text[position:])
    if not sizes:
        raise LadderError("no sizes given")
    return tuple(sorted(sizes, reverse=True))


def _only_separators(text: str) -> None:
    rest = text.strip(_SEPARATORS)
    if rest:
        raise LadderError(f"{rest!r} is not a size in bp or kb")


def read_ladders(path: Path | str) -> list[Ladder]:
    """The ladders stored in a file; no file means no ladders. Raises ``LadderError``."""
    path = Path(path)
    if not path.exists():
        return []
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise LadderError(f"Cannot read {path.name}: {exc}.") from exc
    return list(ladders_from_json(text, path.name))


def write_ladders(ladders: Sequence[Ladder], path: Path | str) -> None:
    """Write all ladders to a file, replacing it. Raises ``LadderError``."""
    path = Path(path)
    names = [ladder.name.casefold() for ladder in ladders]
    if len(set(names)) != len(names):
        raise LadderError("Two ladders must not have the same name.")
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        write_text_atomically(path, ladders_to_json(ladders))
    except (OSError, SequenceFileError) as exc:
        raise LadderError(str(exc)) from exc


@cache
def standard_ladders() -> tuple[Ladder, ...]:
    """The ladders that come with the program."""
    text = resources.files(__package__).joinpath("data/ladders.json").read_text(encoding="utf-8")
    return ladders_from_json(text, "the ladder data")
