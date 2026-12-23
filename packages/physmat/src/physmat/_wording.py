# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Numbers in refusals and warnings that say how two values compare.

Internal module: not part of the package's public API. physmat and galerkin do not depend on each other, so each has its
own copy of this file."""


def told_apart(*values, spec=".6g"):
    """The ``values`` as text, each with its format ``spec`` (one for all, or one per value), with as many more digits as it
    takes for different values to read differently: 1 and 1.0000001, not "1 and 1". Equal values, and values that already
    read differently, keep the given digits."""
    specs = [spec] * len(values) if isinstance(spec, str) else list(spec)
    digits, kinds = [int(s[1:-1]) for s in specs], [s[-1] for s in specs]

    def text(i):
        return format(values[i], f".{digits[i]}{kinds[i]}")

    for i in range(len(values)):
        for j in range(i):
            while values[i] != values[j] and float(text(i)) == float(text(j)) and min(digits[i], digits[j]) < 17:
                digits[i] = digits[j] = min(17, max(digits[i], digits[j]) + 1)
    return [text(i) for i in range(len(values))]
