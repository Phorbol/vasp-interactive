# Vendored ASE

This directory contains the complete Python package from ASE 3.26.0, copied
from the environment used for the OC20NEB VASP 6.4.2 socket calculations.

Upstream: https://gitlab.com/ase/ase, tag `3.26.0` (GNU LGPL v2.1 or later;
see `LICENSE`).

Local change: `calculators/socketio.py::bind_unixsocket()` ignores
`FileNotFoundError` while removing the Unix-socket path. VASP may already
remove that path when its socket client exits; the original unconditional
cleanup then obscured an otherwise completed calculation.

To use this bundled copy with a checkout, prepend `external` to `PYTHONPATH`:

```bash
export PYTHONPATH="$PWD/external:$PWD${PYTHONPATH:+:$PYTHONPATH}"
```
