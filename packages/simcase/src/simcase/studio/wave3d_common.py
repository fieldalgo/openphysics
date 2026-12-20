# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the Studio 3D electromagnetic and acoustic runs share (W1): ``driven3d_runs``, ``induction3d_runs``,
``acoustics3d_runs`` and ``acoustic_modes3d_runs``.

- Reading: the engine's reader, in the engine's words, with the refusal's code and path (no Studio rewording).
- A menu: a run whose answers are of one entry at a time (a driven port, a frequency, a mode) has ``MODES =
  True``; ``heat3d_runs`` passes the request's ``mode`` (1-based, entry 1 when None) to ``at_mode``. The
  refusal of an index outside 1..N names the kind's menu ("port: 1 to N", "frequency: 1 to N", "mode: 1 to N").
- Derived fields, defined once: the modulus of a complex vector, the phase of a complex number in degrees
  (in (-180, 180], numpy's ``angle``; no value (NaN) where the modulus is below 1e-6 of the field's largest) and
  the sound pressure level
  SPL = 20 log10(|p| / (sqrt(2) * 20 uPa)) dB with |p| the amplitude (re 20 uPa rms); |p| = 0 has no level (NaN).
"""

from __future__ import annotations

import copy
import re

import numpy as np

from simcase import Document, DocumentError

#: the reference pressure of the sound pressure level, Pa rms
P_REF = 20e-6
_ENTRY = re.compile(r"[0-9]{1,4}", re.ASCII)


def refusal(exc: DocumentError):
    """``(words, code, path)`` of an engine refusal: its one error diagnostic, else the exception's."""
    errors = [d for d in getattr(exc, "diagnostics", None) or [] if getattr(d, "severity", None) == "error"]
    if len(errors) == 1:
        d = errors[0]
        return d.message, d.code, d.path
    return getattr(exc, "message", None) or str(exc), getattr(exc, "code", None), getattr(exc, "path", None)


def read(doc: dict, refused) -> None:
    """Read a document as Run does: the engine's reader; a refusal in the engine's words, code and path."""
    try:
        Document.from_dict(copy.deepcopy(doc))
    except DocumentError as exc:
        words, code, path = refusal(exc)
        raise refused(400, words, code=code, path=path) from exc


def check_with(check, doc: dict, mesh, refused) -> None:
    """The kind's public check on a kept mesh (nothing is solved), in the engine's words."""
    try:
        check(Document.from_dict(copy.deepcopy(doc)), mesh)
    except DocumentError as exc:
        words, code, path = refusal(exc)
        raise refused(400, words, code=code, path=path) from exc


def studio_words(doc, message: str) -> str:
    """The engine's words of a refusal at the solve, unchanged."""
    return message


def entry_of(count: int, value, words: str) -> int:
    """The 1-based menu entry a request names (a decimal integer, as text or a number; 1 when None)."""
    if value is None:
        return 1
    text = str(value) if isinstance(value, (str, int)) and not isinstance(value, bool) else None
    if text is None or not _ENTRY.fullmatch(text) or not 1 <= int(text) <= count:
        raise ValueError(words.format(count=count))
    return int(text)


def modulus(z) -> np.ndarray:
    """|z| of complex vectors (rows): sqrt(sum |z_i|^2)."""
    z = np.asarray(z)
    return np.sqrt(np.sum(np.abs(z) ** 2, axis=-1))


#: a phase is drawn where its complex value's modulus is at least this fraction of the field's largest modulus
PHASE_FLOOR = 1e-6


def phase_degrees(z, scale=None) -> np.ndarray:
    """arg z in degrees, in (-180, 180]. With ``scale`` (the field's largest modulus), NaN where |z| is below
    ``PHASE_FLOOR`` x scale: the phase of a value at round-off level is noise (post hoc, during implementation: a
    TE10 field's E_x and E_z are round-off, and their phase differs between BLAS kernels)."""
    z = np.asarray(z)
    out = np.degrees(np.angle(z))
    if scale is not None:
        out = np.where(np.abs(z) >= PHASE_FLOOR * float(scale), out, np.nan)
    return out


def sound_pressure_level(amplitude) -> np.ndarray:
    """SPL in dB re 20 uPa rms of a pressure amplitude (Pa); NaN where the amplitude is 0."""
    a = np.asarray(amplitude, dtype=np.float64)
    out = np.full(a.shape, np.nan)
    positive = a > 0
    out[positive] = 20.0 * np.log10(a[positive] / (np.sqrt(2.0) * P_REF))
    return out


def ranges(name: str, values, unit: str) -> dict:
    """``{name_min, name_max}`` of a record field over its finite values (None when it has none)."""
    v = np.asarray(values, dtype=np.float64)
    finite = v[np.isfinite(v)]
    if not len(finite):
        return {f"{name}_min": None, f"{name}_max": None}
    return {f"{name}_min": {"value": float(finite.min()), "unit": unit},
            f"{name}_max": {"value": float(finite.max()), "unit": unit}}


def quantity(value: float, unit: str) -> dict:
    return {"value": float(value), "unit": unit}


def complex_value(z, unit: str) -> dict:
    z = complex(z)
    return {"re": z.real, "im": z.imag, "magnitude": abs(z), "phase_degrees": float(np.degrees(np.angle(z))),
            "unit": unit}
