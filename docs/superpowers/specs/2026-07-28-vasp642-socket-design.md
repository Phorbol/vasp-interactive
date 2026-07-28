# VASP 6.4.2 Socket Compatibility Distribution

## Goal

Publish a reproducible VASP 6.4.2 + Sella socket stack from
`Phorbol/vasp-interactive` without changing the upstream-derived `main` branch
or relying on a manually edited Conda environment.

## Scope

The publication branch is `phorbol/vasp642-socket`.  It contains:

1. The local `vasp_interactive` fixes required by the historical OC20NEB
   Sella/VASP jobs.
2. A vendored copy of ASE 3.26.0 at `external/ase`, including its license.
3. The recovered, minimal ASE socket cleanup patch.
4. Install, runtime, and test documentation that always resolve ASE from the
   vendored source before `vasp-interactive` starts a socket job.

It does not modify upstream `main`, rewrite ASE history, or patch a Conda
environment in place.

## Compatibility Changes

### vasp-interactive

The branch preserves the current local changes:

- Parse `KPOINTS` using ASE's `read_kpoints` routine.
- Use fixed-cell `ISIF = 2`, synchronize stdout by its explicit position
  marker, recognize `POSITIONS AND LATTICE`, and retain VASP stderr when a
  process exits unexpectedly.
- Support OpenMPI 5's `prterun -> prted -> vasp_std` process tree and fall
  back to signalling the launcher when no recognized MPI child is found.
- Do not pass `comm=None` to ASE's socket client; ASE supplies its valid
  communicator default.

### ASE

`external/ase` is sourced from the upstream ASE 3.26.0 release, then receives
exactly this historical patch in `ase/calculators/socketio.py`:

```python
finally:
    try:
        os.unlink(socketfile)
    except FileNotFoundError:
        pass
```

The change handles the expected cleanup race where the peer or another owner
has already removed the Unix socket path.  Other ASE behavior remains upstream
3.26.0 behavior.

## Installation And Resolution

The supported editable installation order is:

```bash
python -m pip install -e external/ase
python -m pip install -e .
```

Runtime scripts prepend the repository's `external/ase` and repository root to
`PYTHONPATH`, so a direct source-tree launch resolves the pinned ASE before any
site-package ASE.  The documentation records this requirement and the VASP
6.4.2 module/command form used in the OC20NEB jobs.

## Validation

The branch must pass:

1. A regression test that deletes an active `/tmp/ipi_*` socket path inside
   `bind_unixsocket` and verifies context cleanup succeeds.
2. A regression test for the OpenMPI 5 `prterun -> prted -> vasp_std` process
   tree.
3. The existing relevant `vasp-interactive` socket tests under the vendored
   ASE installation.
4. A source-resolution check proving both `ase` and `vasp_interactive` import
   from this checkout after the documented installation sequence.

## Release And Maintenance

`external/ase` retains the upstream ASE license and an `UPSTREAM.md` file with
the upstream tag, source URL, and the one local patch.  Future ASE upgrades are
explicit re-vendor operations: start from an upstream release, reapply the
minimal patch only if still necessary, and rerun the validation suite.
