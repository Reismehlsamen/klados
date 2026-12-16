"""The request to AlphaFold DB, without holding up the window.

It is made only when the user asks for it, and sends only the checksum of a protein
(``core/io/alphafold_db.py``). Besides the update check (``gui/updates.py``), the one place
where Klados uses the network.
"""

from __future__ import annotations

from PySide6.QtCore import QObject, QUrl, Signal
from PySide6.QtNetwork import (
    QNetworkAccessManager,
    QNetworkProxyFactory,
    QNetworkReply,
    QNetworkRequest,
)

from core import __version__
from core.io.alphafold_db import entries_from_response, summary_url
from gui.appinfo import APP_NAME

TIMEOUT_MS = 15_000

_Error = QNetworkReply.NetworkError


class AlphaFoldLookup(QObject):
    """Asks for the predictions of one protein; one request at a time."""

    # The predictions, tuple[AlphaFoldEntry, ...]; empty if there is none.
    found = Signal(object)
    # Why there is no answer.
    failed = Signal(str)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        QNetworkProxyFactory.setUseSystemConfiguration(True)
        self._manager = QNetworkAccessManager(self)
        self._reply: QNetworkReply | None = None

    def start(self, checksum: str) -> None:
        """Ask for a checksum; a request still running is dropped."""
        self.abort()
        request = QNetworkRequest(QUrl(summary_url(checksum)))
        # With the version: AlphaFold DB refuses (403) a program that names itself without one.
        request.setHeader(
            QNetworkRequest.KnownHeaders.UserAgentHeader, f"{APP_NAME}/{__version__}"
        )
        request.setTransferTimeout(TIMEOUT_MS)
        self._reply = self._manager.get(request)
        self._reply.finished.connect(self._answered)

    def abort(self) -> None:
        """Drop the request; no signal comes from it any more."""
        reply, self._reply = self._reply, None
        if reply is not None:
            reply.finished.disconnect(self._answered)
            reply.abort()
            reply.deleteLater()

    def _answered(self) -> None:
        reply, self._reply = self._reply, None
        reply.deleteLater()
        status = reply.attribute(QNetworkRequest.Attribute.HttpStatusCodeAttribute)
        if reply.error() in (_Error.OperationCanceledError, _Error.TimeoutError):
            self.failed.emit(self.tr("no answer in time"))
        elif status is None:
            self.failed.emit(reply.errorString())
        else:
            text = bytes(reply.readAll()).decode("utf-8", "replace")
            try:
                entries = entries_from_response(status, text)
            except ValueError:
                self.failed.emit(self.tr("unexpected answer (HTTP {0})").format(status))
            else:
                self.found.emit(entries)
