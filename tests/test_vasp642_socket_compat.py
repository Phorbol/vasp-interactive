from __future__ import annotations

import os
import uuid

from ase.calculators.socketio import bind_unixsocket


def test_bind_unixsocket_ignores_socket_already_removed_on_cleanup():
    socketfile = f"/tmp/ipi_vasp642_{uuid.uuid4().hex}"
    with bind_unixsocket(socketfile):
        os.unlink(socketfile)
