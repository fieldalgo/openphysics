# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""State-space models as files: NumPy and MATLAB archives that can be read back, and Functional Mock-up Units for other tools.

An archive holds numbers and one JSON text; reading it runs no code. The FMU is a Co-Simulation unit of FMI 3.0 or 2.0 with C sources only,
which the importing tool compiles.
"""
import errno
import hashlib
import json
import os
import re
import uuid
import zipfile
from contextlib import contextmanager
from pathlib import Path
from types import MappingProxyType
from xml.sax.saxutils import escape, quoteattr

import numpy as np
from scipy import io

from . import _fmu2_source, _fmu_source
from .core.checks import finite_scalar
from .state_space3d import StateSpaceModel
from .structural_state_space3d import FORCES, MOTIONS, StructuralStateSpaceModel

__all__ = ["export_fmu", "load_state_space", "save_state_space"]

#: characters of a model name, which also names a file and prefixes the functions
LONGEST_NAME = 100
FORMAT, FORMAT_VERSION = "galerkin-state-space", 1
#: arrays of each kind of model with their number of axes; time_range and rigid_mode_count are stored as arrays too
_ARRAYS = {"heat": {"decay_rate": 1, "input_matrix": 2, "output_matrix": 2, "output_offset": 1, "initial_state": 1, "time_range": 1,
                    "checked_frequency": 1, "estimated_relative_error": 2, "estimated_relative_error_of_start": 1},
           "structure": {"natural_frequency": 1, "damping_rate": 1, "input_matrix": 2, "output_matrix": 2, "rigid_mode_count": 0,
                         "frequency_limit": 0, "extent": 0, "checked_frequency": 1, "estimated_relative_error": 2, "interface_position": 2}}
_NAMES = ("input_names", "input_units", "output_names", "output_units")
#: exponents of kg, m, s, K and rad of the units of inputs and outputs
_UNITS = {"W": (1, 2, -3, 0, 0), "W/m^2": (1, 0, -3, 0, 0), "W/m^3": (1, -1, -3, 0, 0), "K": (0, 0, 0, 1, 0), "N": (1, 1, -2, 0, 0),
          "N*m": (1, 2, -2, 0, 0), "Pa": (1, -1, -2, 0, 0), "N/m^3": (1, -2, -2, 0, 0), "m": (0, 1, 0, 0, 0), "rad": (0, 0, 0, 0, 1)}


def _kind(model):
    if isinstance(model, StateSpaceModel):
        return "heat"
    if isinstance(model, StructuralStateSpaceModel):
        return "structure"
    raise TypeError("model must be a StateSpaceModel or a StructuralStateSpaceModel")


@contextmanager
def _replacing(path):
    """A binary file that takes the place of ``path`` only when it was written completely."""
    path = Path(path)
    if not path.parent.is_dir():                      # else the error would name the temporary file
        raise FileNotFoundError(errno.ENOENT, "there is no such folder", str(path.parent))
    # Opened like any other file, so that it gets the usual permissions.
    name = path.parent / f".{path.stem[:40]}-{uuid.uuid4().hex}{path.suffix}"
    try:
        with open(name, "xb") as file:
            yield file
        os.replace(name, path)
    except BaseException:
        name.unlink(missing_ok=True)
        raise


def _fingerprint(metadata, arrays):
    """SHA-256 of the metadata without its own entry and of every array with its name and shape."""
    total = hashlib.sha256(json.dumps({k: v for k, v in metadata.items() if k != "sha256"}, sort_keys=True).encode())
    for name in sorted(arrays):
        value = np.ascontiguousarray(arrays[name], dtype="<f8")
        total.update(f"{name}{arrays[name].shape}".encode())
        total.update(value.tobytes())
    return total.hexdigest()


def _notes(notes):
    """The notes of a model as a list. They go into XML and C text, so each is one line."""
    if isinstance(notes, str) or not isinstance(notes, (tuple, list)) or any(not isinstance(n, str) or not n or not n.isprintable() for n in notes):
        raise ValueError("notes of a model must be a sequence of printable texts of one line")
    return list(notes)


def _archive_type(path):
    suffix = Path(path).suffix.lower()
    if suffix not in (".npz", ".mat"):
        raise ValueError(f"path must end in .npz (NumPy) or .mat (MATLAB), got {str(path)!r}")
    return suffix


def save_state_space(model, path):
    """Write a model to ``path``, a NumPy ``.npz`` or a MATLAB ``.mat`` archive (version 5).

    It holds the arrays of the model under their names, and ``metadata``, a JSON text with the format, its version, the kind of model and the
    names and units, the ``notes`` if the model has any, and a SHA-256 of it all, which shows damage and not intent. The shapes of the mesh are left out, so ``rebuild`` does not work on the model read back.
    """
    kind, suffix = _kind(model), _archive_type(path)
    metadata = {"format": FORMAT, "version": FORMAT_VERSION, "kind": kind, **{name: list(getattr(model, name)) for name in _NAMES}}
    if model.notes:
        metadata["notes"] = _notes(model.notes)
    entries = {name: getattr(model, name) for name in _ARRAYS[kind] if name != "interface_position"}
    if kind == "structure":
        metadata["interface_names"] = list(model.interface_position)
        entries["interface_position"] = np.array(list(model.interface_position.values()), dtype=float).reshape(-1, 3)
    entries = {name: np.asarray(value, dtype=float) for name, value in entries.items()}
    entries["metadata"] = json.dumps({**metadata, "sha256": _fingerprint(metadata, entries)})
    with _replacing(path) as file:
        if suffix == ".npz":
            np.savez(file, **entries)
        else:
            io.savemat(file, entries, oned_as="column", long_field_names=True)


def _entries(path, suffix):
    try:
        if suffix == ".npz":
            with np.load(path, allow_pickle=False) as archive:
                return {name: archive[name] for name in archive.files}
        found = io.loadmat(path, chars_as_strings=True, struct_as_record=True)
        return {name: value for name, value in found.items() if not name.startswith("__")}
    except FileNotFoundError:
        raise
    except Exception as exc:
        raise ValueError(f"{str(path)!r} cannot be read as a state-space model: {exc}") from None


def load_state_space(path):
    """Read a model written by ``save_state_space``. Reading runs no code from the file. Unknown formats and versions, damaged
    and inconsistent files are refused.

    Read ``.mat`` files from sources you trust only: SciPy's reader can crash the process on a damaged one, before any check here.
    """
    suffix = _archive_type(path)
    entries = _entries(path, suffix)

    def refuse(text):
        raise ValueError(f"{str(path)!r} is not a readable state-space model: {text}")

    text = entries.pop("metadata", None)
    if text is None or text.dtype.kind != "U" or text.size != 1:
        refuse("the entry 'metadata' is missing or is not one text")
    try:
        metadata = json.loads(str(text.ravel()[0]))
    except (ValueError, RecursionError):
        refuse("'metadata' is not JSON")
    if not isinstance(metadata, dict) or metadata.get("format") != FORMAT:
        refuse(f"its format is not {FORMAT!r}")
    if metadata.get("version") != FORMAT_VERSION:
        refuse(f"it has version {metadata.get('version')!r} of the format and this galerkin reads version {FORMAT_VERSION}")
    kind = metadata.get("kind")
    if kind not in _ARRAYS:
        refuse(f"the kind {kind!r} is unknown")
    axes = _ARRAYS[kind]
    if set(entries) != set(axes):
        missing, extra = sorted(set(axes) - set(entries)), sorted(set(entries) - set(axes))
        refuse(f"missing entries {missing}, unknown entries {extra}")
    names = {}
    for name in _NAMES + (("interface_names",) if kind == "structure" else ()):
        value = metadata.get(name)
        if not isinstance(value, list) or any(not isinstance(item, str) for item in value):
            refuse(f"{name!r} in 'metadata' must be a list of texts")
        names[name] = tuple(value)
    arrays = {}
    for name, value in entries.items():
        if value.dtype.kind != "f":
            refuse(f"{name!r} must hold real numbers")
        # MATLAB arrays have at least two axes and lie column by column.
        arrays[name] = np.array(value.reshape(-1) if axes[name] == 1 else value.reshape(()) if axes[name] == 0 and value.size == 1 else value,
                                dtype=float, order="C")
        if arrays[name].ndim != axes[name]:
            refuse(f"{name!r} must have {axes[name]} axes")
        if name != "estimated_relative_error" and not np.all(np.isfinite(arrays[name])):
            refuse(f"{name!r} holds a value that is not finite")
    modes, inputs, outputs = len(arrays["damping_rate" if kind == "structure" else "decay_rate"]), len(names["input_names"]), len(names["output_names"])
    shapes = {"input_matrix": (modes, inputs), "output_matrix": (outputs, modes), "estimated_relative_error": (outputs, inputs)}
    if kind == "heat":
        shapes |= {"output_offset": (outputs,), "initial_state": (modes,), "time_range": (2,), "estimated_relative_error_of_start": (outputs,)}
    else:
        shapes |= {"natural_frequency": (modes,), "interface_position": (len(names["interface_names"]), 3)}
    for name, shape in shapes.items():
        if arrays[name].shape != shape:
            refuse(f"{name!r} has the shape {arrays[name].shape}, not {shape}")
    if len(names["input_units"]) != inputs or len(names["output_units"]) != outputs:
        refuse("names and units differ in number")
    if metadata.get("sha256") != _fingerprint(metadata, arrays):
        refuse("its contents do not match their checksum: the file is damaged or was changed")
    for side in ("input", "output"):
        if len(set(names[f"{side}_names"])) != len(names[f"{side}_names"]):
            refuse(f"{side}_names holds a name twice")
        unknown = sorted(set(names[f"{side}_units"]) - set(_UNITS))
        if unknown:
            refuse(f"{side}_units holds the unknown units {unknown}")
    if np.any(arrays["checked_frequency"] < 0):
        refuse("a checked frequency is negative")
    try:
        common = {**{name: names[name] for name in _NAMES}, "notes": tuple(_notes(metadata.get("notes", [])))}
    except ValueError as exc:
        refuse(str(exc))
    if kind == "heat":
        if not np.all(arrays["decay_rate"] > 0):
            refuse("a decay rate is not positive")
        if not 0 < arrays["time_range"][0] < arrays["time_range"][1]:
            refuse("time_range must hold a shortest and a longer positive time")
        return StateSpaceModel(**{**arrays, "time_range": tuple(arrays["time_range"].tolist())}, **common)
    rigid = float(arrays["rigid_mode_count"])
    if np.any(arrays["natural_frequency"] < 0) or np.any(arrays["damping_rate"] < 0) or rigid != int(rigid) or not 0 <= rigid <= modes:
        refuse("a frequency or damping rate is negative, or rigid_mode_count is no count")
    if np.any(arrays["natural_frequency"][:int(rigid)] != 0) or np.any(arrays["natural_frequency"][int(rigid):] == 0):
        refuse("rigid_mode_count does not match the frequencies that are 0")
    if not arrays["frequency_limit"] > 0 or not arrays["extent"] > 0:
        refuse("frequency_limit and extent must be positive")
    for key in names["interface_names"]:
        for side, parts in (("input", FORCES), ("output", MOTIONS)):
            wanted, held = [f"{key}.{part}" for part in parts], names[f"{side}_names"]
            first = held.index(wanted[0]) if wanted[0] in held else 0
            if list(held[first:first + 6]) != wanted:
                refuse(f"the interface {key!r} has no six {side}s of its own")
    position = MappingProxyType(dict(zip(names["interface_names"], arrays["interface_position"])))
    return StructuralStateSpaceModel(**{**arrays, "rigid_mode_count": int(rigid), "frequency_limit": float(arrays["frequency_limit"]),
                                        "extent": float(arrays["extent"]),
                                        "interface_position": position}, **common)


def _c_table(name, values):
    """A constant C array; ``repr`` gives every number so that it is read back bit for bit."""
    values = np.asarray(values, dtype=float)

    def row(items):
        return "{" + ", ".join(repr(float(x)) for x in items) + "}"

    size = "".join(f"[{n}]" for n in values.shape)
    body = row(values) if values.ndim == 1 else "{\n" + ",\n".join("    " + row(items) for items in values) + "}"
    return f"static const double {name}{size} = {body};\n"


def _c_source(model, kind, identifier, start, version):
    tables = {"input_matrix": model.input_matrix, "output_matrix": model.output_matrix, "input_start": start}
    if kind == "heat":
        tables |= {"decay_rate": model.decay_rate, "output_offset": model.output_offset, "initial_state": model.initial_state}
    else:
        tables |= {"stiffness": (2 * np.pi * model.natural_frequency) ** 2, "damping_rate": model.damping_rate,
                   "output_offset": np.zeros(len(model.output_names)), "initial_state": np.zeros(model.order)}
    data = "".join(_c_table(name, values) for name, values in tables.items())
    marks = {"ID": identifier, "INPUTS": len(model.input_names), "OUTPUTS": len(model.output_names),
             "MODES": tables["input_matrix"].shape[0], "DATA": f"#define STATES {model.order}\n\n" + data,
             "STEP": _fmu_source.HEAT_STEP if kind == "heat" else _fmu_source.STRUCTURE_STEP,
             # Last, since notes are free text: a mark in them stays as it is, and they cannot end the comment.
             "DESCRIPTION": _description(model, kind).replace("*/", "* /").replace("/*", "/ *")}
    text = _fmu_source.SOURCE if version == "3.0" else _fmu2_source.SOURCE
    for mark, value in marks.items():
        text = text.replace(f"@{mark}@", str(value).strip() + ("\n" if mark in ("DATA", "STEP") else ""))
    return text


def _description(model, kind):
    if kind == "heat":
        text = (f"State-space model of heat conduction, built for responses {model.time_range[0]:.6g} s to {model.time_range[1]:.6g} s after a "
                "change of an input")
    else:
        text = f"State-space model of structural vibration, built for frequencies up to {model.frequency_limit:.6g} Hz"
    return ". ".join([text, *_notes(model.notes)])


def _units(model):
    lines = []
    for unit in dict.fromkeys((*model.input_units, *model.output_units)):
        base = " ".join(f'{name}="{power}"' for name, power in zip(("kg", "m", "s", "K", "rad"), _UNITS[unit]) if power)
        lines.append(f"    <Unit name={quoteattr(unit)}><BaseUnit {base}/></Unit>")
    return ["  <UnitDefinitions>", *lines, "  </UnitDefinitions>"]


def _model_description_2(model, kind, model_name, identifier, token, start):
    """modelDescription.xml of FMI 2.0, whose lists of outputs count the variables from 1 and do not use value references."""
    lines = ['<?xml version="1.0" encoding="UTF-8"?>',
             f'<fmiModelDescription fmiVersion="2.0" modelName={quoteattr(model_name)} guid="{token}"',
             f'  description={quoteattr(_description(model, kind))} generationTool="galerkin" variableNamingConvention="flat">',
             f'  <CoSimulation modelIdentifier="{identifier}" canHandleVariableCommunicationStepSize="true" canNotUseMemoryManagementFunctions="true">',
             f'    <SourceFiles><File name="{identifier}.c"/></SourceFiles>', "  </CoSimulation>", *_units(model),
             '  <LogCategories><Category name="logStatusError" description="Errors"/></LogCategories>', "  <ModelVariables>",
             '    <ScalarVariable name="time" valueReference="0" causality="independent" variability="continuous"><Real/></ScalarVariable>']
    first = 1 + len(model.input_names)
    for i, (name, unit) in enumerate(zip(model.input_names, model.input_units)):
        lines.append(f'    <ScalarVariable name={quoteattr(name)} valueReference="{1 + i}" causality="input" variability="continuous">'
                     f'<Real unit={quoteattr(unit)} start="{float(start[i])!r}"/></ScalarVariable>')
    for i, (name, unit) in enumerate(zip(model.output_names, model.output_units)):
        lines.append(f'    <ScalarVariable name={quoteattr(name)} valueReference="{first + i}" causality="output" variability="continuous" initial="calculated">'
                     f'<Real unit={quoteattr(unit)}/></ScalarVariable>')
    lines += ["  </ModelVariables>", "  <ModelStructure>"]
    # No output depends on an input at the same instant.
    for element in ("Outputs", "InitialUnknowns"):
        unknown = [f'      <Unknown index="{1 + first + i}" dependencies=""/>' for i in range(len(model.output_names))]
        lines += [f"    <{element}>", *unknown, f"    </{element}>"] if unknown else []
    return "\n".join([*lines, "  </ModelStructure>", "</fmiModelDescription>", ""])


def _model_description(model, kind, model_name, identifier, token, start):
    lines = ['<?xml version="1.0" encoding="UTF-8"?>',
             f'<fmiModelDescription fmiVersion="3.0" modelName={quoteattr(model_name)} instantiationToken="{token}"',
             f'  description={quoteattr(_description(model, kind))} generationTool="galerkin" variableNamingConvention="flat">',
             f'  <CoSimulation modelIdentifier="{identifier}" canHandleVariableCommunicationStepSize="true"/>', *_units(model), "  <ModelVariables>",
             '    <Float64 name="time" valueReference="0" causality="independent" variability="continuous"/>']
    for i, (name, unit) in enumerate(zip(model.input_names, model.input_units)):
        lines.append(f'    <Float64 name={quoteattr(name)} valueReference="{1 + i}" causality="input" unit={quoteattr(unit)} start="{float(start[i])!r}"/>')
    first = 1 + len(model.input_names)
    for i, (name, unit) in enumerate(zip(model.output_names, model.output_units)):
        lines.append(f'    <Float64 name={quoteattr(name)} valueReference="{first + i}" causality="output" unit={quoteattr(unit)}/>')
    lines += ["  </ModelVariables>", "  <ModelStructure>"]
    # No output depends on an input at the same instant.
    for element in ("Output", "InitialUnknown"):
        lines += [f'    <{element} valueReference="{first + i}" dependencies=""/>' for i in range(len(model.output_names))]
    return "\n".join([*lines, "  </ModelStructure>", "</fmiModelDescription>", ""])


def _build_description(identifier):
    return "\n".join(['<?xml version="1.0" encoding="UTF-8"?>', '<fmiBuildDescription fmiVersion="3.0">',
                      f'  <BuildConfiguration modelIdentifier="{identifier}">', '    <SourceFileSet language="C99">',
                      f'      <SourceFile name="{identifier}.c"/>',
                      # The names of a shared library have no prefix; the headers of FMI drop it when this is defined.
                      '      <PreprocessorDefinition name="FMI3_OVERRIDE_FUNCTION_PREFIX" optional="true" '
                      'description="Define it for a shared library, whose functions have no prefix"/>', "    </SourceFileSet>", "  </BuildConfiguration>",
                      "</fmiBuildDescription>", ""])


def export_fmu(model, path, *, model_name, input_start=None, version="3.0"):
    """Write a model as a Functional Mock-up Unit for Co-Simulation, FMI ``version`` "3.0" or "2.0", with C sources and no binaries.

    ``path`` ends in ``.fmu``. ``model_name`` appears in the importing tool. Inputs are constant over a communication step, as with
    ``simulate(..., hold=True)``, and the step is then exact for any size. ``input_start`` {input name: value} sets inputs before the tool
    does; it is needed for ambient temperatures, whose start would otherwise be 0 K, and is 0 for the others.
    """
    kind = _kind(model)
    if version not in ("3.0", "2.0"):
        raise ValueError(f"version {version!r} of FMI is not supported; use '3.0' or '2.0'")
    if Path(path).suffix.lower() != ".fmu":
        raise ValueError(f"path must end in .fmu, got {str(path)!r}")
    if not isinstance(model_name, str) or not model_name.strip() or not model_name.isprintable():
        raise ValueError("model_name must be a printable text")
    if len(model_name) > LONGEST_NAME:
        raise ValueError(f"model_name must have at most {LONGEST_NAME} characters, got {len(model_name)}")
    names = (*model.input_names, *model.output_names, "time")
    twice = sorted({name for name in names if names.count(name) > 1})
    if twice:
        raise ValueError(f"an FMU needs different names for all inputs and outputs, and 'time' is its own; used twice: {twice}")
    if not all(name.isprintable() for name in names):
        raise ValueError("names of inputs and outputs must be printable")
    given = {} if input_start is None else dict(input_start)
    unknown = sorted(set(given) - set(model.input_names), key=str)
    if unknown:
        raise ValueError(f"input_start names {unknown}, which are no inputs of the model")
    cold = [name for name, unit in zip(model.input_names, model.input_units) if unit == "K" and name not in given]
    if cold:
        raise ValueError(f"input_start must give the temperature inputs {cold}: they would start at 0 K")
    start = np.array([finite_scalar(given.get(name, 0.0), f"input_start[{name!r}]") for name in model.input_names])
    identifier = re.sub(r"\W", "_", model_name, flags=re.ASCII)
    identifier = identifier if identifier[0].isalpha() else "m" + identifier
    source = _c_source(model, kind, identifier, start, version)
    describe = _model_description if version == "3.0" else _model_description_2
    # The token ties the description to the code: it changes with either.
    draft = describe(model, kind, model_name, identifier, "", start)
    token = "{" + hashlib.sha256((source + draft).encode()).hexdigest() + "}"
    if version == "3.0":
        extra = {"sources/buildDescription.xml": _build_description(identifier)}
    else:
        marks = {"ID": identifier, "NAME": escape(model_name), "DESCRIPTION": escape(_description(model, kind))}
        extra = {"documentation/index.html": re.sub("@(ID|NAME|DESCRIPTION)@", lambda mark: marks[mark[1]], _fmu2_source.NOTES)}
    files = {"modelDescription.xml": describe(model, kind, model_name, identifier, token, start), **extra, f"sources/{identifier}.c": source.replace("@TOKEN@", token)}
    with _replacing(path) as file, zipfile.ZipFile(file, "w", zipfile.ZIP_DEFLATED) as archive:
        for name, text in files.items():
            # A fixed date: the same model gives the same file.
            archive.writestr(zipfile.ZipInfo(name, (1980, 1, 1, 0, 0, 0)), text.encode(), zipfile.ZIP_DEFLATED)
