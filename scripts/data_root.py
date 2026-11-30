"""Shared Beast data-root resolution for Agescape paper-1 scripts.

Every script that used to hardcode ``/home/reza/projects/agescape-revision-data``
(or the older ``/home/reza/projects/agescape/data/interim`` tree, or the
MSSM scratch file) now resolves its paths through this module, so a fresh
person can point the scripts at their own data directory without editing
analysis code.

Resolution priority for the data root (highest first):

1. An explicit ``--data-root`` command-line argument, where the script
   defines one. Pass the parsed value to :func:`resolve_data_root` (or use
   :func:`add_data_root_argument` to add the flag to an ``argparse`` parser).
2. The ``AGESCAPE_DATA_ROOT`` environment variable, for example::

       export AGESCAPE_DATA_ROOT=/data/agescape-revision-data

3. The Beast default ``/home/reza/projects/agescape-revision-data``, so
   existing Beast runs keep working unchanged when neither of the above
   is set.

Related paths, each with its own override because they live outside the
data root:

- ``AGESCAPE_REPO_ROOT`` (see :func:`resolve_repo_root`): the repository
  checkout itself. Defaults to the checkout that contains this file, which
  on Beast is ``/home/reza/projects/agescape-revision``. Used for
  ``file://`` result links and ``scratch/`` paths that used to hardcode
  the Beast checkout path.
- ``AGESCAPE_LEGACY_DATA_ROOT`` (see :func:`resolve_legacy_interim_root`):
  the pre-revision ``agescape/data`` tree, default
  ``/home/reza/projects/agescape/data/interim``. Only the four scripts
  written before the revision-data layout still reference it
  (``run_rev3_composition_fly_worm_zebrafish.py``,
  ``run_rev3_entropy_mature_mouse_lung.py``,
  ``run_rev3_randomness_variability_test.py``,
  ``split_m1_qc_cleaned_per_tissue.py``).
- ``AGESCAPE_MSSM_PATH`` (see :func:`resolve_mssm_path`): the MSSM
  ``mssm.h5ad`` scratch file, default
  ``/home/reza/workspace/rev2-mssm-null-scratch/mssm.h5ad``. Only the
  Block 9 scripts reference it; the Block 6 scripts read
  ``<data-root>/mssm.h5ad`` instead.

This module uses only the standard library, so any script can import it
with ``from scripts.data_root import resolve_data_root`` (after inserting
the repository root into ``sys.path``, as the other ``scripts.*`` imports
already do).
"""

from __future__ import annotations

import os
from pathlib import Path

#: Default data root: the Beast absolute path every script used to hardcode.
DEFAULT_DATA_ROOT = Path("/home/reza/projects/agescape-revision-data")

#: Default legacy interim tree, used by the four pre-revision scripts.
DEFAULT_LEGACY_INTERIM_ROOT = Path("/home/reza/projects/agescape/data/interim")

#: Default MSSM scratch file, used by the Block 9 scripts.
DEFAULT_MSSM_PATH = Path("/home/reza/workspace/rev2-mssm-null-scratch/mssm.h5ad")

#: Environment variable that overrides the data root.
DATA_ROOT_ENV_VAR = "AGESCAPE_DATA_ROOT"

#: Environment variable that overrides the repository root.
REPO_ROOT_ENV_VAR = "AGESCAPE_REPO_ROOT"

#: Environment variable that overrides the legacy interim tree.
LEGACY_DATA_ROOT_ENV_VAR = "AGESCAPE_LEGACY_DATA_ROOT"

#: Environment variable that overrides the MSSM scratch file.
MSSM_PATH_ENV_VAR = "AGESCAPE_MSSM_PATH"


def resolve_data_root(explicit=None) -> Path:
    """Return the data root.

    Priority: ``explicit`` (a ``--data-root`` value) first, then the
    ``AGESCAPE_DATA_ROOT`` environment variable, then the Beast default
    :data:`DEFAULT_DATA_ROOT`. An empty environment value counts as unset.
    """
    if explicit is not None:
        return Path(explicit)
    env = os.environ.get(DATA_ROOT_ENV_VAR)
    if env:
        return Path(env)
    return DEFAULT_DATA_ROOT


def data_path(*parts: str) -> Path:
    """Join relative ``parts`` under the resolved data root."""
    return resolve_data_root().joinpath(*parts)


def resolve_data_root_with_repo_fallback(repo_root: Path) -> Path:
    """Return the data root for scripts that derived it from the repo dir name.

    Priority: the ``AGESCAPE_DATA_ROOT`` environment variable if set, else
    ``<repo-parent>/<repo-name>-data``. On Beast with the env unset this
    returns the historical path ``/home/reza/projects/agescape-revision-data``
    (the repo dir is ``agescape-revision``), so Beast runs are unchanged.
    A fresh clone with ``AGESCAPE_DATA_ROOT`` set gets the configured root
    instead of a sibling directory named after the clone.
    """
    env = os.environ.get(DATA_ROOT_ENV_VAR)
    if env:
        return Path(env)
    repo_root = Path(repo_root)
    return repo_root.parent / f"{repo_root.name}-data"


def resolve_repo_root(explicit=None) -> Path:
    """Return the repository checkout root.

    Priority: ``explicit`` first, then the ``AGESCAPE_REPO_ROOT``
    environment variable, then the checkout that contains this file
    (``<repo>/scripts/data_root.py``, so its parent's parent). On Beast
    that is ``/home/reza/projects/agescape-revision``.
    """
    if explicit is not None:
        return Path(explicit)
    env = os.environ.get(REPO_ROOT_ENV_VAR)
    if env:
        return Path(env)
    return Path(__file__).resolve().parents[1]


def repo_path(*parts: str) -> Path:
    """Join relative ``parts`` under the resolved repository root."""
    return resolve_repo_root().joinpath(*parts)


def resolve_legacy_interim_root(explicit=None) -> Path:
    """Return the pre-revision ``agescape/data/interim`` tree.

    Priority: ``explicit`` first, then the ``AGESCAPE_LEGACY_DATA_ROOT``
    environment variable, then the Beast default
    :data:`DEFAULT_LEGACY_INTERIM_ROOT`.
    """
    if explicit is not None:
        return Path(explicit)
    env = os.environ.get(LEGACY_DATA_ROOT_ENV_VAR)
    if env:
        return Path(env)
    return DEFAULT_LEGACY_INTERIM_ROOT


def legacy_interim_path(*parts: str) -> Path:
    """Join relative ``parts`` under the resolved legacy interim tree."""
    return resolve_legacy_interim_root().joinpath(*parts)


def resolve_mssm_path(explicit=None) -> Path:
    """Return the MSSM ``mssm.h5ad`` scratch file path.

    Priority: ``explicit`` first, then the ``AGESCAPE_MSSM_PATH``
    environment variable, then the Beast default
    :data:`DEFAULT_MSSM_PATH`.
    """
    if explicit is not None:
        return Path(explicit)
    env = os.environ.get(MSSM_PATH_ENV_VAR)
    if env:
        return Path(env)
    return DEFAULT_MSSM_PATH


def add_data_root_argument(parser):
    """Add ``--data-root`` to an ``argparse`` parser and return the parser.

    The argument defaults to ``None``, which means "not given": callers
    pass ``args.data_root`` to :func:`resolve_data_root`, which then falls
    back to ``AGESCAPE_DATA_ROOT`` and the Beast default. An explicit
    flag therefore beats the environment variable, as documented above.
    """
    parser.add_argument(
        "--data-root",
        type=Path,
        default=None,
        help=(
            "Root of the Agescape data tree (default: $AGESCAPE_DATA_ROOT, "
            "else /home/reza/projects/agescape-revision-data)."
        ),
    )
    return parser
