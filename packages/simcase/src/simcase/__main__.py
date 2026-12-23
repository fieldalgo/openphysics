# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The ``simcase`` and ``simcase-run`` commands and ``python -m simcase``: the command line at one BLAS thread."""

from . import limit_blas_threads


def main(argv=None) -> int:
    limit_blas_threads()  # before the command line imports NumPy
    from .cli import main as command
    return command(argv)


if __name__ == "__main__":
    raise SystemExit(main())
