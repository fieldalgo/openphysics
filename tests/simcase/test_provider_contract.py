# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The contract of the ``openphysics.providers`` entry points, protocol 1.

Two kinds of check:

* **Installed providers.** Test-only provider distributions (``data/provider_contract``) are
  assembled into wheels here, installed by pip into a temporary folder, and discovered through
  their entry points in a fresh process with only that folder added to the path. A working
  provider is listed and its kind validates, runs (with progress events), runs from the
  command line and is listed by Studio; a provider that fails to import, one that declares
  protocol 2 and one that claims a built-in type are listed as unavailable while the rest run.
* **The recorded surface.** ``simcase/provider_protocol_1.json`` records what protocol 1
  holds fixed. The live surface (``PhysicsKind`` fields and defaults, the manifest keys and
  values ``check_manifest`` accepts, the listing keys, the entry-point group) is computed
  here by introspection and by probing ``check_manifest``, and compared with the record: a
  removed or changed element fails as breaking, a new one as additive and not recorded.
"""

from __future__ import annotations

import base64
import copy
import dataclasses
import hashlib
import json
import os
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

from simcase import providers, registry
from simcase.providers import ProviderError, ProviderInfo

HERE = Path(__file__).resolve().parent
SOURCES = HERE / "data" / "provider_contract"
EXAMPLES = HERE.parents[1] / "examples" / "simcase"

#: distribution name -> (version, module, entry-point name)
DISTRIBUTIONS = {
    "openphysics-contract-provider": ("1.2.3", "contract_echo", "contract-echo"),
    "openphysics-contract-broken": ("0.1", "contract_broken", "contract-broken"),
    "openphysics-contract-future": ("2.0", "contract_future", "contract-future"),
    "openphysics-contract-thief": ("0.1", "contract_thief", "contract-thief"),
}
ECHO_DOCUMENT = {
    "openphysics": "0.3",
    "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}},
    "physics": {"p": {"type": "contract.echo", "count": 3, "temperature": "26.85 degC"}},
}


# -- building and installing the test-only distributions -------------------------------------------

def _hash(data: bytes) -> str:
    return "sha256=" + base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode("ascii")


def build_wheel(distribution: str, out: Path, *, record: bool = True, entry_point: str | None = None) -> Path:
    """A pure-Python wheel of one test-only provider module: METADATA, WHEEL, entry_points.txt, RECORD."""
    version, module, name = DISTRIBUTIONS[distribution]
    stem = distribution.replace("-", "_")
    info = f"{stem}-{version}.dist-info"
    target = entry_point or f"{module}:provider"
    files = {
        f"{module}.py": (SOURCES / f"{module}.py").read_bytes(),
        f"{info}/METADATA": (f"Metadata-Version: 2.1\nName: {distribution}\nVersion: {version}\n"
                             "Summary: test-only OpenPhysics provider\n").encode("utf-8"),
        f"{info}/WHEEL": b"Wheel-Version: 1.0\nGenerator: openphysics-tests\nRoot-Is-Purelib: true\nTag: py3-none-any\n",
        f"{info}/entry_points.txt": f"[{providers.GROUP}]\n{name} = {target}\n".encode("utf-8"),
    }
    if record:
        lines = [f"{path},{_hash(data)},{len(data)}" for path, data in files.items()] + [f"{info}/RECORD,,"]
        files[f"{info}/RECORD"] = ("\n".join(lines) + "\n").encode("utf-8")
    wheel = out / f"{stem}-{version}-py3-none-any.whl"
    with zipfile.ZipFile(wheel, "w", zipfile.ZIP_DEFLATED) as archive:
        for path, data in files.items():
            archive.writestr(zipfile.ZipInfo(path, date_time=(2026, 1, 1, 0, 0, 0)), data)
    return wheel


def pip_install(wheels: list[Path], target: Path) -> subprocess.CompletedProcess:
    """pip installs the wheels into ``target`` (no index, no dependencies)."""
    env = dict(os.environ, PIP_DISABLE_PIP_VERSION_CHECK="1", PIP_NO_INPUT="1", PYTHONUTF8="1")
    return subprocess.run([sys.executable, "-m", "pip", "install", "--no-index", "--no-deps", "--no-compile",
                           "--target", str(target), *map(str, wheels)],
                          capture_output=True, text=True, encoding="utf-8", errors="replace", env=env, timeout=600)


def _child_env(target: Path) -> dict:
    path = os.pathsep.join(filter(None, [str(target), os.environ.get("PYTHONPATH")]))
    return dict(os.environ, PYTHONPATH=path, PYTHONUTF8="1", MPLBACKEND="Agg")


@pytest.fixture(scope="module")
def installed(tmp_path_factory):
    """The four test-only distributions, installed by pip into one folder, and the report of a fresh process."""
    root = tmp_path_factory.mktemp("providers")
    wheels_dir, target = root / "wheels", root / "site"
    wheels_dir.mkdir()
    wheels = [build_wheel(name, wheels_dir) for name in DISTRIBUTIONS]
    done = pip_install(wheels, target)
    assert done.returncode == 0, done.stdout + done.stderr
    echo = root / "echo.json"
    echo.write_text(json.dumps(ECHO_DOCUMENT), encoding="utf-8")
    builtin = EXAMPLES / "thermal_slab.json"
    child = subprocess.run([sys.executable, str(SOURCES / "contract_check.py"), str(echo), str(builtin)],
                           capture_output=True, text=True, encoding="utf-8", errors="replace",
                           env=_child_env(target), cwd=root, timeout=600)
    assert child.returncode == 0, child.stdout + child.stderr
    return {"root": root, "target": target, "echo": echo, "report": json.loads(child.stdout)}


def _listed(report) -> dict:
    return {p["name"]: p for p in report["listing"]}


# -- C1: a pip-installed provider is discovered and called ------------------------------------------

def test_pip_wrote_the_distributions_entry_points(installed):
    infos = sorted(p.name for p in installed["target"].glob("*.dist-info"))
    assert infos == sorted(f"{d.replace('-', '_')}-{v}.dist-info" for d, (v, _, _) in DISTRIBUTIONS.items())
    for info in installed["target"].glob("*.dist-info"):
        assert (info / "INSTALLER").read_text(encoding="utf-8").strip() == "pip"
        assert (info / "entry_points.txt").read_text(encoding="utf-8").startswith(f"[{providers.GROUP}]")


def test_an_installed_provider_is_listed_after_the_builtin(installed):
    listing = installed["report"]["listing"]
    assert [p["name"] for p in listing] == ["openphysics-fem", "contract-broken", "contract-echo",
                                            "contract-future", "contract-thief"]
    echo = _listed(installed["report"])["contract-echo"]
    assert (echo["status"], echo["error"]) == ("available", None)
    assert (echo["distribution"], echo["version"], echo["protocol"]) == ("openphysics-contract-provider", "1.2.3", 1)
    assert sorted(echo["kinds"]) == ["contract.echo", "contract.sum"]
    assert installed["report"]["supported_protocols"] == [1]


def test_an_installed_providers_kind_runs_a_format_03_document(installed):
    echo = installed["report"]["echo"]
    # 26.85 degC is 300 K in SI: twice that is 600 K; three progress events, one per count
    assert echo["values"] == {"count": 3, "doubled_temperature": 600.0, "events": 3}
    assert echo["events"] == [{"event": "echo_step", "step": i, "steps": 3} for i in (1, 2, 3)]
    assert installed["report"]["echo_without_callback"] == {"count": 3, "doubled_temperature": 600.0, "events": 0}
    assert echo["kind"] == "contract.echo"
    assert echo["result_types"] == ["contract_echo.EchoResult"]
    assert "contract echo: count 3, temperature 300.0 K" in echo["summary"]


def _cli(installed, *argv):
    return subprocess.run([sys.executable, "-m", "simcase", *argv], capture_output=True, text=True,
                          encoding="utf-8", errors="replace", env=_child_env(installed["target"]),
                          cwd=installed["root"], timeout=600)


def test_an_installed_providers_kind_runs_from_the_command_line(installed):
    checked = _cli(installed, "validate", installed["echo"].name)
    assert checked.returncode == 0, checked.stderr
    assert "contract echo: count 3, temperature 300.0 K" in checked.stdout
    out = installed["root"] / "cli_run"
    ran = _cli(installed, "run", "--quiet", installed["echo"].name, "--out", str(out))
    assert ran.returncode == 0, ran.stderr
    saved = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert saved == {"count": 3, "doubled_temperature": 600.0, "events": 0}


def test_studio_lists_the_installed_providers(installed):
    studio = installed["report"]["studio"]
    assert studio["status"] == 200
    listed = {p["name"]: p for p in studio["body"]["providers"]}
    assert list(listed) == [p["name"] for p in installed["report"]["listing"]]
    assert listed["contract-echo"]["kinds"] == ["contract.echo", "contract.sum"]
    assert listed["contract-echo"]["distribution"] == "openphysics-contract-provider"


# -- C3: order, isolation, protocol and claims through installed providers --------------------------

def test_a_provider_that_fails_to_import_is_unavailable_by_name(installed):
    broken = _listed(installed["report"])["contract-broken"]
    assert broken["status"] == "unavailable" and broken["kinds"] == {}
    assert broken["distribution"] == "openphysics-contract-broken"
    assert broken["error"].startswith("ModuleNotFoundError: ")
    assert "contract_dependency_that_is_not_installed" in broken["error"]


def test_a_provider_of_another_protocol_is_refused_naming_the_versions(installed):
    future = _listed(installed["report"])["contract-future"]
    assert future["status"] == "unavailable" and future["version"] == "2.0" and future["protocol"] == 2
    assert future["error"] == ("ProviderError: declares protocol 2; this simcase reads protocol 1 "
                               "(supported protocols: 1)")


def test_a_provider_claiming_a_builtin_type_is_refused_and_the_builtin_kind_stays(installed):
    thief = _listed(installed["report"])["contract-thief"]
    assert thief["status"] == "unavailable" and "already claimed by 'thermal.steady2d'" in thief["error"]
    builtin = installed["report"]["builtin"]
    assert builtin["kind"] == "thermal.steady2d" and builtin["result"] != "str"
    assert "contract.thief" not in builtin["kinds"] and "contract.future" not in builtin["kinds"]
    assert {"contract.echo", "contract.sum"} <= set(builtin["kinds"])


# -- C2: the working provider uses every protocol 1 element ----------------------------------------

def test_the_contract_provider_covers_protocol_1(installed):
    contract = providers.protocol_contract(1)
    manifest = contract["manifest"]
    kinds = _listed(installed["report"])["contract-echo"]["kinds"]
    used_kind_keys = {key for entry in kinds.values() for key in entry}
    ports = [port for entry in kinds.values() for port in entry["ports"]]
    used = {
        "kind_keys": used_kind_keys,
        "port_keys": {key for port in ports for key in port},
        "process": {entry["process"] for entry in kinds.values()},
        "direction": {port["direction"] for port in ports},
        "location": {port["location"] for port in ports},
        "combine": {port["combine"] for port in ports if "combine" in port},
    }
    wanted = {
        "kind_keys": set(manifest["kind_keys"]["required"]) | set(manifest["kind_keys"]["optional"]),
        "port_keys": set(manifest["port_keys"]["required"]) | set(manifest["port_keys"]["input_only"]),
        "process": set(manifest["process"]), "direction": set(manifest["direction"]),
        "location": set(manifest["location"]), "combine": set(manifest["combine"]),
    }
    coverage = {key: (len(used[key] & wanted[key]), len(wanted[key])) for key in wanted}
    assert coverage == {key: (len(wanted[key]), len(wanted[key])) for key in wanted}, coverage
    echo = _listed(installed["report"])["contract-echo"]
    # the provider attributes: name, version and protocol are listed; kinds() and manifest() gave the kinds
    assert set(contract["provider_attributes"]) == {"kinds", "manifest", "name", "protocol", "version"}
    assert echo["name"] and echo["version"] and echo["protocol"] == 1 and echo["kinds"]
    # the PhysicsKind options of the contract: on_event (events counted) and slots (a format 0.3 document read)
    assert len(installed["report"]["echo"]["events"]) == 3


# -- E2: a wheel pip refuses fails the test, it does not skip ---------------------------------------

def test_a_wheel_without_record_is_refused_by_pip(tmp_path):
    wheel = build_wheel("openphysics-contract-provider", tmp_path, record=False)
    done = pip_install([wheel], tmp_path / "site")
    assert done.returncode != 0
    assert "RECORD" in done.stdout + done.stderr


def test_an_entry_point_to_a_missing_attribute_is_unavailable(tmp_path):
    """E1 in reverse: discovery really goes through the installed entry point."""
    wheel = build_wheel("openphysics-contract-provider", tmp_path, entry_point="contract_echo:no_such_provider")
    done = pip_install([wheel], tmp_path / "site")
    assert done.returncode == 0, done.stdout + done.stderr
    code = ("import json; from simcase import providers; "
            "print(json.dumps([p.as_dict() for p in providers.providers()]))")
    child = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, encoding="utf-8",
                           errors="replace", env=_child_env(tmp_path / "site"), cwd=tmp_path, timeout=600)
    assert child.returncode == 0, child.stderr
    listed = {p["name"]: p for p in json.loads(child.stdout)}
    assert listed["contract-echo"]["status"] == "unavailable"
    assert "no_such_provider" in listed["contract-echo"]["error"]


# -- C4: the version marker -------------------------------------------------------------------------

def test_the_version_marker():
    assert providers.PROTOCOL == 1 and providers.SUPPORTED_PROTOCOLS == (1,)
    contract = providers.protocol_contract()
    assert contract == providers.protocol_contract(1)
    assert contract["protocol"] == providers.PROTOCOL
    assert json.loads(json.dumps(contract)) == contract
    for version in (0, 2, "1", True, None):
        with pytest.raises(ProviderError, match=r"is not one this simcase reads \(supported protocols: 1\)$"):
            providers.protocol_contract(version)


def test_protocol_1_is_still_read():
    """Protocol 1 stays readable for at least one minor release after protocol 2 is added: this
    fails the release that drops it. Remove 1 here only together with SUPPORTED_PROTOCOLS, once
    a minor release has read both."""
    assert providers.SUPPORTED_PROTOCOLS == tuple(sorted(providers.SUPPORTED_PROTOCOLS))
    assert 1 in providers.SUPPORTED_PROTOCOLS and providers.PROTOCOL in providers.SUPPORTED_PROTOCOLS
    assert providers.protocol_contract(1)["protocol"] == 1


# -- C5: the live surface against the record --------------------------------------------------------

def _default(f: dataclasses.Field):
    if f.default is not dataclasses.MISSING:
        return {"required": False, "default": f.default}
    if f.default_factory is not dataclasses.MISSING:
        return {"required": False, "default": f.default_factory()}
    return {"required": True}


def _accepted(manifest) -> bool:
    try:
        providers.check_manifest(manifest)
    except ProviderError:
        return False
    return True


def _probe_manifest(record: dict) -> dict:
    """What ``check_manifest`` accepts, in the record's shape: recorded entries that still pass, plus
    the values and keys the checker's own tables add."""
    port = {"name": "p", "direction": "output", "quantity": "temperature", "unit": "K", "location": "node"}
    entry = {"types": ["probe.type"], "field": "probe", "engine": "probe", "process": "in_process", "ports": [port]}

    def wrap(kind_entry):
        return {"kinds": {"probe": kind_entry}}

    live: dict = {"keys": ["kinds"] if _accepted(wrap(entry)) else []}
    kind_keys = set(record["kind_keys"]["required"]) | set(record["kind_keys"]["optional"]) | set(providers._KIND_KEYS)
    required, optional = [], []
    samples = {"types": ["probe.type"], "field": "probe", "engine": "probe", "process": "in_process",
               "ports": [port], "ui": {"label": "probe"}}
    for key in sorted(kind_keys):
        without = {k: v for k, v in entry.items() if k != key}
        if key in entry and not _accepted(wrap(without)):
            required.append(key)
        elif _accepted(wrap({**without, key: samples.get(key, {})})):
            optional.append(key)
    live["kind_keys"] = {"required": required, "optional": optional}
    port_keys = (set(record["port_keys"]["required"]) | set(record["port_keys"]["input_only"])
                 | set(providers._PORT_KEYS))
    required, input_only = [], []
    for key in sorted(port_keys):
        without = {k: v for k, v in port.items() if k != key}
        if key in port and not _accepted(wrap({**entry, "ports": [without]})):
            required.append(key)
        elif key not in port:
            as_input = {**port, "direction": "input", key: "single"}
            as_output = {**port, key: "single"}
            if _accepted(wrap({**entry, "ports": [as_input]})) and not _accepted(wrap({**entry, "ports": [as_output]})):
                input_only.append(key)
            elif _accepted(wrap({**entry, "ports": [as_output]})):
                required.append(f"{key} (accepted on outputs)")
    # an output port without 'combine' must stay valid, and an input port needs it
    if not _accepted(wrap(entry)):
        required.append("combine (on outputs)")
    if _accepted(wrap({**entry, "ports": [{**port, "direction": "input"}]})):
        input_only.append("combine (optional on inputs)")
    live["port_keys"] = {"required": required, "input_only": input_only}
    tables = {"process": providers.PROCESSES, "direction": providers.DIRECTIONS,
              "location": providers.LOCATIONS, "combine": providers.COMBINES}
    for name, table in tables.items():
        values = []
        for value in sorted(set(record[name]) | set(table)):
            if name == "process":
                ok = _accepted(wrap({**entry, "process": value}))
            elif name == "combine":
                ok = _accepted(wrap({**entry, "ports": [{**port, "direction": "input", "combine": value}]}))
            elif name == "direction":
                probe = {**port, "direction": value, **({"combine": "single"} if value == "input" else {})}
                ok = _accepted(wrap({**entry, "ports": [probe]}))
            else:
                ok = _accepted(wrap({**entry, "ports": [{**port, "location": value}]}))
            if ok:
                values.append(value)
        live[name] = values
    return live


def live_surface(record: dict) -> dict:
    """The protocol surface of this simcase, in the record's shape."""
    info = ProviderInfo("probe", "1", "probe", 1, "available", manifest={"kinds": {}})
    return {
        "protocol": providers.PROTOCOL,
        "entry_point_group": providers.GROUP,
        "builtin_provider": providers.BUILTIN,
        "provider_name_pattern": providers._PROVIDER_NAME.pattern.removesuffix("\\Z"),
        "provider_attributes": record["provider_attributes"],      # held by the installed tests (C1, C3)
        "physics_kind_fields": {f.name: _default(f) for f in dataclasses.fields(registry.PhysicsKind)},
        "manifest": _probe_manifest(record["manifest"]),
        "listing_keys": sorted(info.as_dict()),
        "statuses": record["statuses"],                            # held by the installed tests (C1, C3)
    }


def compare(record: dict, live: dict) -> tuple[list[str], list[str]]:
    """(breaking, additive): what the live surface lost or changed, and what it adds, against the record."""
    breaking, additive = [], []

    def walk(rec, cur, path):
        if isinstance(rec, dict) and isinstance(cur, dict):
            for key in rec:
                if key == "about":
                    continue
                if key not in cur:
                    breaking.append(f"{path}{key}: removed")
                else:
                    walk(rec[key], cur[key], f"{path}{key}.")
            for key in cur:
                if key not in rec:
                    entry = cur[key]
                    if isinstance(entry, dict) and entry.get("required") is True:
                        breaking.append(f"{path}{key}: added as required")
                    else:
                        additive.append(f"{path}{key}: added")
        elif isinstance(rec, list) and isinstance(cur, list):
            for item in rec:
                if item not in cur:
                    breaking.append(f"{path[:-1]}: {item!r} removed")
            for item in cur:
                if item not in rec:
                    additive.append(f"{path[:-1]}: {item!r} added")
        elif rec != cur:
            breaking.append(f"{path[:-1]}: {rec!r} became {cur!r}")

    walk(record, live, "")
    return breaking, additive


def test_the_live_protocol_surface_matches_the_record():
    record = providers.protocol_contract(1)
    breaking, additive = compare(record, live_surface(record))
    assert not breaking, ("a breaking change to protocol 1; a change like this needs a new protocol "
                          f"version: {breaking}")
    assert not additive, ("an addition to protocol 1 that provider_protocol_1.json does not record; record "
                          f"it by hand (and in the docs) or keep it internal: {additive}")


def test_the_comparison_classifies_changes():
    record = providers.protocol_contract(1)
    live = live_surface(record)
    assert compare(record, live) == ([], [])
    changed = copy.deepcopy(live)
    changed["manifest"]["location"].remove("grid")
    changed["manifest"]["location"].append("cell")
    changed["physics_kind_fields"]["accepts_on_event"]["default"] = True
    changed["physics_kind_fields"]["new_required"] = {"required": True}
    changed["physics_kind_fields"]["new_optional"] = {"required": False, "default": None}
    changed["listing_keys"].remove("error")
    changed["entry_point_group"] = "openphysics.plugins"
    breaking, additive = compare(record, changed)
    assert sorted(breaking) == sorted([
        "manifest.location: 'grid' removed", "physics_kind_fields.accepts_on_event.default: False became True",
        "physics_kind_fields.new_required: added as required", "listing_keys: 'error' removed",
        "entry_point_group: 'openphysics.providers' became 'openphysics.plugins'"])
    assert sorted(additive) == sorted(["manifest.location: 'cell' added", "physics_kind_fields.new_optional: added"])


def test_the_record_ships_in_the_package():
    from importlib import resources
    shipped = resources.files("simcase").joinpath("provider_protocol_1.json")
    assert shipped.is_file()
    assert json.loads(shipped.read_text(encoding="utf-8")) == providers.protocol_contract(1)


def test_sources_of_the_test_providers_use_only_documented_names():
    """The fixture is written against the published contract: no private simcase name."""
    for source in SOURCES.glob("contract_*.py"):
        text = source.read_text(encoding="utf-8")
        assert "._" not in text.replace("__", ""), source.name
        assert "simcase.providers" not in text, source.name


def test_nothing_was_installed_into_the_test_environment():
    from importlib import metadata
    names = {d.metadata["Name"] for d in metadata.distributions()}
    assert not names & set(DISTRIBUTIONS), "a test-only provider leaked into the test environment"
