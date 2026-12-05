# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""gmshio's text files and Gmsh's messages are UTF-8 whatever the locale.

``generate`` writes the ``.geo`` script as UTF-8, ``read_msh`` reads the ``.msh`` as
UTF-8, and Gmsh's output is decoded as UTF-8 with ``errors="backslashreplace"``.
Before, all three used the locale encoding, measured on Linux with Gmsh 4.15.2:

* ASCII locale (``LC_ALL=C``, ``-X utf8=0``): ``generate`` raised
  ``UnicodeEncodeError`` from ``write_text`` for ``é`` and ``공동``, and ``read_msh``
  raised ``UnicodeDecodeError`` on meshine's UTF-8 ``.msh``;
* cp1252 locale (``en_US.CP1252``, ``-X utf8=0``), the encoding of Windows set up for
  Western European languages: ``é`` was written as the single byte 0xE9, which Gmsh
  copied into the ``.msh`` (a file that is not UTF-8), ``공동`` raised
  ``UnicodeEncodeError``, and meshine's UTF-8 ``.msh`` raised ``UnicodeDecodeError``;
* any locale, UTF-8 included: a Gmsh syntax error next to ``é`` prints the byte
  0xC3 alone (``syntax error (\\xc3)``), and decoding that raised
  ``UnicodeDecodeError`` in place of Gmsh's message.

The locale cannot be changed inside a running Python, so each case runs in a child
Python started with ``-X utf8=0``: on POSIX under ``LC_ALL=C`` and, where the locale is
installed, ``en_US.CP1252``; on Windows under the runner's own code page. The cases
without Gmsh drive ``generate`` against a stand-in executable (``FAKE_GMSH``) that
records the script's bytes and echoes the names it read, so they also run where Gmsh
is not installed; the cases marked ``needs_gmsh`` check what Gmsh itself does with
the bytes and are skipped without a gmsh executable.
"""

import hashlib
import json
import os
import subprocess
import sys
import tempfile
import textwrap
from pathlib import Path

import pytest

import gmshio
from gmshio import MshFormatError, find_gmsh, generate, geo, read_msh

DATA = Path(__file__).parent / "data"
#: written by meshine's ``write_msh`` (one tetrahedron, region "공동", boundary "é")
MESHINE_MSH = DATA / "meshine_utf8_names.msh"
GMSHIO_ROOT = str(Path(gmshio.__file__).resolve().parents[1])

needs_gmsh = pytest.mark.skipif(find_gmsh() is None, reason="gmsh executable not found")

NAMES = {"volume_name": "공동", "boundary_name": "é"}


def _child_env(locale_name):
    env = {k: v for k, v in os.environ.items()
           if k not in ("PYTHONUTF8", "PYTHONIOENCODING", "LANG", "LANGUAGE")
           and not k.startswith("LC_")}
    if locale_name is not None:
        env.update(LC_ALL=locale_name, LANG=locale_name, PYTHONCOERCECLOCALE="0")
    return env


def _locale_encoding(locale_name):
    out = subprocess.run([sys.executable, "-X", "utf8=0", "-c",
                          "import locale; print(locale.getpreferredencoding(False))"],
                         env=_child_env(locale_name), capture_output=True, text=True, check=True)
    return out.stdout.strip()


def _locales():
    if os.name == "nt":
        return [pytest.param(None, id="windows-code-page")]
    found = [pytest.param("C", id="C")]
    if _locale_encoding("en_US.CP1252").replace("-", "").lower() == "cp1252":
        found.append(pytest.param("en_US.CP1252", id="cp1252"))
    return found


LOCALES = _locales()


def _in_child(locale_name, body, prelude="", **variables):
    """Run ``body`` in a child Python whose locale encoding is not UTF-8; return its JSON."""
    encoding = _locale_encoding(locale_name)
    if encoding.replace("-", "").lower() in ("utf8", "utf8mb4"):
        pytest.skip(f"the locale encoding here is {encoding}: no non-UTF-8 locale to test")
    script = textwrap.dedent("""
        import json, locale, sys
        sys.path.insert(0, {root!r})
        import gmshio
        result = {{"encoding": locale.getpreferredencoding(False), "gmshio": gmshio.__file__}}
        variables = json.loads({variables!r})
    """).format(root=GMSHIO_ROOT, variables=json.dumps(variables)) + textwrap.dedent(prelude) + textwrap.dedent(body) + \
        "\nprint(json.dumps(result))\n"
    # A file, not -c: under LC_ALL=C the command line cannot carry the names.
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "child.py"
        path.write_text(script, encoding="utf-8")
        proc = subprocess.run([sys.executable, "-X", "utf8=0", str(path)],
                              env=_child_env(locale_name), capture_output=True,
                              encoding="utf-8", errors="backslashreplace")
    assert proc.returncode == 0, proc.stderr
    result = json.loads(proc.stdout.strip().splitlines()[-1])
    assert result["encoding"] == encoding
    assert Path(result["gmshio"]).resolve() == Path(gmshio.__file__).resolve()
    return result


# -- read_msh ------------------------------------------------------------------

def test_meshine_utf8_fixture_reads_its_names():
    m = read_msh(MESHINE_MSH)
    assert m.physical_names == {(2, 1): "é", (3, 1): "공동"}
    assert m.points.shape == (4, 3)


@pytest.mark.parametrize("locale_name", LOCALES)
def test_meshine_utf8_fixture_reads_its_names_in_a_non_utf8_locale(locale_name):
    result = _in_child(locale_name, """
        names = gmshio.read_msh(variables["path"]).physical_names
        result["names"] = sorted([list(k), v] for k, v in names.items())
    """, path=str(MESHINE_MSH))
    assert result["names"] == [[[2, 1], "é"], [[3, 1], "공동"]]


def test_crlf_lines_read_like_lf_lines(tmp_path):
    crlf = tmp_path / "crlf.msh"
    crlf.write_bytes(MESHINE_MSH.read_bytes().replace(b"\n", b"\r\n"))
    a, b = read_msh(MESHINE_MSH), read_msh(crlf)
    assert a.physical_names == b.physical_names
    assert a.entity_physical == b.entity_physical
    assert (a.points == b.points).all()
    assert [(x.type, x.entity_tag, x.cells.tolist(), x.element_tags.tolist()) for x in a.blocks] == \
        [(x.type, x.entity_tag, x.cells.tolist(), x.element_tags.tolist()) for x in b.blocks]


def test_a_msh_that_is_not_utf8_names_the_path_line_and_byte(tmp_path):
    # what Gmsh writes from a .geo saved as cp1252: é is the single byte 0xE9
    path = tmp_path / "cp1252.msh"
    path.write_bytes(MESHINE_MSH.read_bytes().replace("é".encode(), b"\xe9"))
    with pytest.raises(MshFormatError) as info:
        read_msh(path)
    message = str(info.value)
    assert f"path {str(path)!r} is not UTF-8" in message
    assert "the byte 0xe9 at line 6, column 6 (byte offset 57)" in message
    assert """the line is b'2 1 "\\xe9"'""" in message
    assert "save the .geo as UTF-8" in message
    assert isinstance(info.value.__cause__, UnicodeDecodeError)


def test_a_binary_msh_is_reported_as_binary_not_as_bad_utf8(tmp_path):
    path = tmp_path / "bin.msh"
    path.write_bytes(b"$MeshFormat\n4.1 1 8\n\x01\x00\x00\x00\n$EndMeshFormat\n$Nodes\n\xff\xfe\x00\n")
    with pytest.raises(MshFormatError, match="binary MSH not supported"):
        read_msh(path)


# -- generate against a stand-in Gmsh ------------------------------------------

#: A stand-in for the gmsh executable: it saves the bytes of the script it is given,
#: writes a one-tetrahedron .msh carrying the script's physical names byte for byte,
#: and prints them. With FAKE_GMSH_FAIL set it prints an error the way Gmsh does after
#: a syntax error next to "é" (the byte 0xC3 alone) and exits with status 1.
FAKE_GMSH = r'''
import os, re, sys
args = sys.argv[1:]
geo = open(args[1], "rb").read()
out = args[args.index("-o") + 1]
open(out + ".seen.geo", "wb").write(geo)
names = dict((kind, name) for kind, name in
             re.findall(rb'Physical (Surface|Volume)\("([^"]*)"\)', geo))
template = open(os.environ["FAKE_GMSH_TEMPLATE"], "rb").read()
msh = (template.replace('2 1 "\xc3\xa9"'.encode("latin-1"), b'2 1 "' + names[b"Surface"] + b'"')
       .replace('3 1 "\xea\xb3\xb5\xeb\x8f\x99"'.encode("latin-1"), b'3 1 "' + names[b"Volume"] + b'"'))
sys.stdout.buffer.write(b"Info    : physical names " + b" ".join(names.values()) + b"\n")
if os.environ.get("FAKE_GMSH_FAIL"):
    sys.stderr.buffer.write(b"Error   : '" + args[1].encode() + b"', line 9: syntax error (\xc3)\n")
    sys.exit(1)
open(out, "wb").write(msh)
'''

#: The child replaces the gmsh executable with ``python FAKE_GMSH``, keeping every
#: argument gmshio passes to subprocess.run (so the decoding gmshio asks for applies).
STAND_IN = """
    import os, subprocess, sys
    from pathlib import Path
    from gmshio import generate, geo
    real_run = subprocess.run
    def run(cmd, **kwargs):
        return real_run([sys.executable, os.environ["GMSH_EXECUTABLE"], *cmd[1:]], **kwargs)
    subprocess.run = run
"""


def _stand_in(tmp_path, monkeypatch):
    fake = tmp_path / "fake_gmsh.py"
    fake.write_text(FAKE_GMSH, encoding="utf-8")
    monkeypatch.setenv("GMSH_EXECUTABLE", str(fake))
    monkeypatch.setenv("FAKE_GMSH_TEMPLATE", str(MESHINE_MSH))
    monkeypatch.delenv("FAKE_GMSH_FAIL", raising=False)


@pytest.mark.parametrize("locale_name", LOCALES)
def test_generate_writes_utf8_and_reads_the_names_back_in_a_non_utf8_locale(
        locale_name, tmp_path, monkeypatch):
    _stand_in(tmp_path, monkeypatch)
    out = tmp_path / "m.msh"
    result = _in_child(locale_name, prelude=STAND_IN, body="""
        m = generate(geo.box_cavity(1, 1, 1, 0.5, **variables["names"]), dim=3, out=variables["out"])
        result["names"] = sorted(m.physical_names.values())
    """, names=NAMES, out=str(out))
    assert result["names"] == ["é", "공동"]
    script = Path(str(out) + ".seen.geo").read_bytes()
    # write_text keeps text mode, as before the change: "\n" becomes os.linesep (CRLF on Windows)
    expected = str(geo.box_cavity(1, 1, 1, 0.5, **NAMES)).replace("\n", os.linesep)
    assert script == expected.encode("utf-8")
    assert 'Physical Volume("공동")'.encode("utf-8") in script


@pytest.mark.parametrize("locale_name", LOCALES)
def test_gmsh_messages_are_decoded_as_utf8_in_a_non_utf8_locale(locale_name, tmp_path, monkeypatch):
    _stand_in(tmp_path, monkeypatch)
    monkeypatch.setenv("FAKE_GMSH_FAIL", "1")
    result = _in_child(locale_name, prelude=STAND_IN, body="""
        try:
            generate(geo.box_cavity(1, 1, 1, 0.5, **variables["names"]), dim=3)
        except RuntimeError as exc:
            result["error"] = str(exc)
    """, names=NAMES)
    assert result["error"].startswith("gmsh failed:\nInfo    : physical names 공동 é\n")
    assert result["error"].endswith("line 9: syntax error (\\xc3)\n")


def test_ascii_geo_bytes_are_unchanged(tmp_path, monkeypatch):
    # The script gmshio writes for ASCII names, byte for byte as before the change: the
    # SHA-256 digests of the scripts main wrote, measured before it (Linux, UTF-8 locale).
    # Main wrote the script in text mode, so its line ends are os.linesep (CRLF on Windows);
    # the digests are of the "\n" form, and the line ends are checked separately.
    _stand_in(tmp_path, monkeypatch)
    real_run = subprocess.run
    monkeypatch.setattr(subprocess, "run", lambda cmd, **kwargs: real_run(
        [sys.executable, os.environ["GMSH_EXECUTABLE"], *cmd[1:]], **kwargs))
    cases = {
        "box": (geo.box_cavity(1, 1, 1, 0.5),
                "fc338683343ddd6c5494a6a4ed3cf96a4a8861a33e3c9b66c9818669105f607f"),
        "box_named": (geo.box_cavity(2, 1, 0.5, 0.25, volume_name="air", boundary_name="wall"),
                      "3069648cb9251707aae3e1249198e57e6adb241680e1e6679ddcf7a92381df1a"),
    }
    for key, (text, digest) in cases.items():
        out = tmp_path / f"{key}.msh"
        generate(text, dim=3, out=out)
        seen = Path(str(out) + ".seen.geo").read_bytes()
        lf = seen.replace(os.linesep.encode(), b"\n")
        assert seen == lf.replace(b"\n", os.linesep.encode())
        assert hashlib.sha256(lf).hexdigest() == digest


# -- Gmsh itself ---------------------------------------------------------------

@needs_gmsh
@pytest.mark.parametrize("locale_name", LOCALES)
def test_gmsh_copies_the_utf8_name_bytes_into_the_msh(locale_name, tmp_path):
    # The child finds Gmsh as the parent does; GMSH_EXECUTABLE=find_gmsh() would name the
    # wheel's launcher, which starts whichever python PATH gives (gmsh_command does not).
    out = tmp_path / "m.msh"
    result = _in_child(locale_name, """
        from gmshio import generate, geo
        m = generate(geo.box_cavity(1, 1, 1, 0.5, **variables["names"]), dim=3, out=variables["out"])
        result["names"] = sorted(m.physical_names.values())
    """, names=NAMES, out=str(out))
    assert result["names"] == ["é", "공동"]
    data = out.read_bytes()
    names = data[data.index(b"$PhysicalNames"):data.index(b"$EndPhysicalNames")]
    # Gmsh writes the .msh in text mode: CRLF on Windows (measured, gmsh 4.15.2 wheel)
    expected = '$PhysicalNames\n2\n2 2 "é"\n3 1 "공동"\n'.replace("\n", os.linesep)
    assert names == expected.encode("utf-8")


@needs_gmsh
@pytest.mark.parametrize("locale_name", LOCALES)
def test_gmsh_error_with_a_non_ascii_name_reaches_the_caller(locale_name):
    result = _in_child(locale_name, """
        from gmshio import generate
        try:
            generate('Point(1) = {0, 0, 0};\\nError("café 공동");\\n', dim=2,
                     extra_args=("-setnumber", "General.AbortOnError", "2"))
        except RuntimeError as exc:
            result["error"] = str(exc)
    """)
    assert result["error"].startswith("gmsh failed:\n")
    assert "café 공동" in result["error"]


@needs_gmsh
def test_gmsh_syntax_error_after_a_utf8_byte_reaches_the_caller():
    # Gmsh quotes the byte its parser stopped at: here 0xC3, the first of the two bytes of
    # "é", which is not UTF-8 alone. It is shown as \xc3, whatever the locale.
    with pytest.raises(RuntimeError) as info:
        generate("Point(1) = {0, 0, 0};\nfooé = ;\n", dim=2,
                 extra_args=("-setnumber", "General.AbortOnError", "2"))
    assert str(info.value).startswith("gmsh failed:\n")
    assert "syntax error (\\xc3)" in str(info.value)
