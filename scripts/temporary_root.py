# Copyright (c) d-SEAMS developers
"""One directory for the temporary files of a run and of the programs it starts."""

import contextlib
import os
import tempfile


@contextlib.contextmanager
def temporary_root(prefix="seams-"):
    """Give a run one directory for its temporary files, and remove it at the end.

    The programs the run starts get it as ``TMPDIR``, so what they leave goes
    as well: a snippet of the manual may call ``mkdtemp``, and Open MPI keeps
    its session directory for the next program.

    >>> with temporary_root("seams-doctest-") as root:
    ...     inner = tempfile.mkdtemp()
    ...     os.path.dirname(inner) == root == os.environ["TMPDIR"]
    True
    >>> os.path.exists(root)
    False
    """
    kept = tempfile.tempdir
    shared = os.environ.get("TMPDIR")
    with tempfile.TemporaryDirectory(prefix=prefix) as root:
        tempfile.tempdir = root
        os.environ["TMPDIR"] = root
        try:
            yield root
        finally:
            tempfile.tempdir = kept
            if shared is None:
                del os.environ["TMPDIR"]
            else:
                os.environ["TMPDIR"] = shared
