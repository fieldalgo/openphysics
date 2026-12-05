"""Physical volumes with one name in a file ``read_msh`` reads.

Two physical volumes with one name raised ``ValueError("region_names must be unique
strings")`` from ``Mesh3D``, which says neither the file nor the tags. ``read_msh`` now
refuses them with ``GmshFormatError`` naming the path and both tags, as it does two
boundary groups with one name.

Every file is written as bytes, so the tests see the same bytes on Windows.
"""

import pytest

from galerkin import read_msh
from galerkin.gmsh import GmshFormatError


def _two_volumes(first, second, named=True):
    """One tetrahedron in each of two physical volumes 1 and 2, named ``first`` and ``second``."""
    names = f'3 1 "{first}"\n3 2 "{second}"\n' if named else ""
    text = ("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
            f"$PhysicalNames\n{2 if named else 0}\n{names}$EndPhysicalNames\n"
            "$Nodes\n5\n1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0 0 1\n5 0 0 -1\n$EndNodes\n"
            "$Elements\n2\n1 4 2 1 1 1 2 3 4\n2 4 2 2 2 1 3 2 5\n$EndElements\n")
    return text.encode("utf-8")


def test_two_volumes_with_one_name_are_refused_with_the_path(tmp_path):
    path = tmp_path / "dup.msh"
    path.write_bytes(_two_volumes("core", "core"))
    with pytest.raises(GmshFormatError) as info:
        read_msh(path)
    message = str(info.value)
    assert message.startswith(f"read_msh: path {str(path)!r}: physical volumes 1 and 2 are both "
                              f"named 'core'")
    assert "regions are looked up by name" in message


def test_an_unnamed_volume_clashing_with_a_numeric_name_is_refused(tmp_path):
    path = tmp_path / "dup.msh"
    text = _two_volumes("2", "x").replace(b'3 2 "x"\n', b"").replace(b"$PhysicalNames\n2", b"$PhysicalNames\n1")
    path.write_bytes(text)
    with pytest.raises(GmshFormatError, match="tag 2 has no name, so it is called by its number"):
        read_msh(path)


def test_two_volumes_with_their_own_names_still_read(tmp_path):
    path = tmp_path / "ok.msh"
    path.write_bytes(_two_volumes("core", "clad"))
    back = read_msh(path)
    assert back.region_names == ["core", "clad"] and back.regions.tolist() == [0, 1]
    path.write_bytes(_two_volumes("", "", named=False))
    assert read_msh(path).region_names == ["1", "2"]
