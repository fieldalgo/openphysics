# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The ``simcase-studio`` and ``openphysics`` commands and ``python -m simcase.studio``: Studio at one BLAS thread."""

from simcase import limit_blas_threads


def main(argv=None):
    limit_blas_threads()  # before the server imports NumPy; its child processes inherit it
    from .server import main as serve
    return serve(argv)


def product_main(argv=None):
    """The ``openphysics`` command: Studio opened on its model workspace."""
    limit_blas_threads()
    from .server import product_main as serve
    return serve(argv)


if __name__ == "__main__":
    main()
