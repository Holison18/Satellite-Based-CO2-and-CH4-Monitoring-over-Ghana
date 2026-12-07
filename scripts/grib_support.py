"""
grib_support.py

Windows-specific fix required before importing cfgrib/eccodes anywhere in
this project.

The `eccodes` PyPI package ships a working binary wheel on Linux/macOS but
NOT on Windows -- on Windows it's binding code only, with no compiled
ecCodes library attached, so a bare `import cfgrib` fails with
`RuntimeError: Cannot find the ecCodes library`. `ecmwflibs` (also a
dependency here) bundles a working `eccodes.dll`, but the `findlibs`
version cfgrib depends on (0.1.3) has no built-in awareness of `ecmwflibs`
as a source and expects an exact `libeccodes.dll` filename in a handful of
fixed locations, none of which match how `ecmwflibs` installs. The one
source `findlibs` tries that *can* find it is `ctypes.util.find_library`,
which relies on the OS's own DLL search order -- so putting the
`ecmwflibs` package directory on `PATH` before the first `eccodes` import
is what actually makes it discoverable. Verified working on this machine
(2026-09-23): `eccodes.codes_get_api_version()` returns successfully once
this is applied, whereas it errors without it.

Usage: call `ensure_eccodes_importable()` before any `import cfgrib` or
`import eccodes` (directly, or indirectly via `xarray.open_dataset(...,
engine="cfgrib")`).
"""

import os


def ensure_eccodes_importable():
    import ecmwflibs
    lib_dir = os.path.dirname(ecmwflibs.__file__)
    if lib_dir not in os.environ.get("PATH", ""):
        os.environ["PATH"] = lib_dir + os.pathsep + os.environ.get("PATH", "")
