"""Updates: whether there is a newer Klados, and its setup, checked.

Klados asks GitHub for the latest release of the public repository: at start at most once
a day, if the settings allow it, or through "Help > Check for Updates". The setup is
downloaded, compared with the SHA-256 digest GitHub lists for it, and run silently when
Klados closes (``gui/update_commands.py``). Besides ``gui/alphafold_lookup.py``, the one
place where Klados uses the network; it sends nothing but the request.
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

from PySide6.QtCore import QObject, QProcess, QUrl, Signal
from PySide6.QtNetwork import (
    QNetworkAccessManager,
    QNetworkProxyFactory,
    QNetworkReply,
    QNetworkRequest,
)

from core import __version__
from gui.appinfo import APP_NAME

LATEST_RELEASE = "https://api.github.com/repos/Reismehlsamen/klados/releases/latest"
# What a release brings for this system; a release without it is no update here.
ASSET_SUFFIX = "-macos-arm64.dmg" if sys.platform == "darwin" else "-setup.exe"
TIMEOUT_MS = 30_000  # without data for so long; a download may take longer in all

_Error = QNetworkReply.NetworkError


@dataclass(frozen=True)
class Update:
    version: str  # without the "v" of the tag
    url: str  # of the setup; on a Mac, of the disk image
    sha256: str  # its digest, as hex
    page: str  # the release on GitHub


def version_numbers(version: str) -> tuple[int, ...]:
    """``"v0.10.1"`` as ``(0, 10, 1)``; ``ValueError`` for anything else."""
    return tuple(int(part) for part in version.removeprefix("v").split("."))


def update_from_release(release: object, current: str = __version__) -> Update | None:
    """The setup of ``release`` (GitHub's answer, parsed) if it is newer than ``current``
    and has a SHA-256 digest; ``ValueError`` if the answer is not a release."""
    try:
        version = release["tag_name"].removeprefix("v")
        if version_numbers(version) <= version_numbers(current):
            return None
        for asset in release["assets"]:
            kind, _, digest = (asset.get("digest") or "").partition(":")
            if asset["name"].endswith(ASSET_SUFFIX) and kind == "sha256" and digest:
                return Update(version, asset["browser_download_url"], digest, release["html_url"])
    except (AttributeError, KeyError, TypeError) as exc:
        raise ValueError("not a release") from exc
    return None  # shortcut: a release whose setup is not uploaded yet counts as none


def matches(data: bytes, sha256: str) -> bool:
    return hashlib.sha256(data).hexdigest() == sha256.lower()


def is_packaged() -> bool:
    return bool(getattr(sys, "frozen", False))


def can_install() -> bool:
    """Only the installed Windows program can replace itself; on a Mac and run from source,
    Klados only says that there is a newer version."""
    return sys.platform == "win32" and is_packaged()


def setup_path(update: Update) -> Path:
    # Named from the checked version, not from the answer, so the name stays a plain file name.
    return Path(tempfile.gettempdir()) / f"{APP_NAME}-{update.version}-setup.exe"


def remove_old_setups() -> None:
    """Delete the setups left in the temporary folder; called once Klados is up to date."""
    for old in Path(tempfile.gettempdir()).glob(f"{APP_NAME}-*-setup.exe"):
        with contextlib.suppress(OSError):  # still running, or gone already
            old.unlink()


def run_setup(path: Path, *, start_again: bool) -> bool:
    """Run the setup without questions; it installs where Klados is (same AppId) and, with
    ``start_again``, shows its progress and starts Klados afterwards (``installer/setup.iss``)."""
    arguments = ["/SUPPRESSMSGBOXES", "/NORESTART", "/CLOSEAPPLICATIONS"]
    arguments += ["/SILENT", "/RELAUNCH=1"] if start_again else ["/VERYSILENT"]
    started, _pid = QProcess.startDetached(str(path), arguments)
    return started


class Updater(QObject):
    """Asks for the latest release and fetches its setup; one check at a time."""

    # The setup of a newer version lies checked on disk: (Update, Path).
    ready = Signal(object, object)
    # A newer version that this Klados cannot install (Update).
    available = Signal(object)
    # The setup of a newer version is being downloaded (Update).
    downloading = Signal(object)
    # There is no newer version.
    current = Signal()
    # Why the check or the download failed.
    failed = Signal(str)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        QNetworkProxyFactory.setUseSystemConfiguration(True)
        self._manager = QNetworkAccessManager(self)
        self._reply: QNetworkReply | None = None
        self._update: Update | None = None

    def check(self) -> None:
        """Ask for the latest release; while a check runs, nothing more."""
        if self._reply is None:
            self._get(LATEST_RELEASE, self._answered)

    def _get(self, url: str, slot) -> None:
        request = QNetworkRequest(QUrl(url))
        request.setHeader(QNetworkRequest.KnownHeaders.UserAgentHeader, f"{APP_NAME}/{__version__}")
        request.setTransferTimeout(TIMEOUT_MS)
        self._reply = self._manager.get(request)
        self._reply.finished.connect(slot)

    def _body(self) -> bytes | None:
        """What the reply just finished brought, or ``None`` after saying why not."""
        reply, self._reply = self._reply, None
        reply.deleteLater()
        if reply.error() in (_Error.OperationCanceledError, _Error.TimeoutError):
            self.failed.emit(self.tr("no answer in time"))
        elif reply.error() != _Error.NoError:
            self.failed.emit(reply.errorString())
        else:
            return bytes(reply.readAll())
        return None

    def _answered(self) -> None:
        body = self._body()
        if body is None:
            return
        try:
            update = update_from_release(json.loads(body))
        except ValueError:  # also what json raises
            self.failed.emit(self.tr("unexpected answer from GitHub"))
            return
        if update is None:
            remove_old_setups()
            self.current.emit()
        elif not can_install():
            self.available.emit(update)
        elif setup_path(update).is_file() and matches(
            setup_path(update).read_bytes(), update.sha256
        ):
            self.ready.emit(update, setup_path(update))
        else:
            self._update = update
            self.downloading.emit(update)
            self._get(update.url, self._downloaded)

    def _downloaded(self) -> None:
        body = self._body()
        if body is None:
            return
        update = self._update
        if not matches(body, update.sha256):
            self.failed.emit(self.tr("the download does not match its checksum"))
            return
        try:
            setup_path(update).write_bytes(body)
        except OSError as exc:
            self.failed.emit(str(exc))
            return
        self.ready.emit(update, setup_path(update))
