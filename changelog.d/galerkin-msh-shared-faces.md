# Fixed

## English

- `galerkin`: **`write_msh` refuses a solid exterior face that lies in the node sets of two boundary names.** Each face went to the first such name in `physical`, so the other name read back smaller without a word: on `box_mesh(1, 1, 1, 2, 2, 2)` with `x0` and a `wall` of every boundary node, `physical={"x0": 1, "wall": 2}` gave `wall` 40 of its 48 faces. It now raises `ValueError` before the file opens, naming both names and the number of shared faces. Writing the face under both names was measured and rejected: `Mesh3D.check()` fails on such a file (a face tagged twice) and a Gmsh 4.15.2 re-save duplicates or drops faces. Node sets that meet only at edges, and every mesh that wrote before, are written byte for byte as before. [galerkin](docs/packages/galerkin/overview.md)

## 한국어

- `galerkin`: **두 경계 이름의 절점 집합에 함께 드는 입체 외부 면을 `write_msh`가 거부합니다.** 면마다 `physical`에서 먼저 나오는 이름으로 가서, 다른 이름은 아무 말 없이 작아져 돌아왔습니다. `box_mesh(1, 1, 1, 2, 2, 2)`에 `x0`과 모든 경계 절점을 담은 `wall`을 두고 `physical={"x0": 1, "wall": 2}`로 쓰면 `wall`은 면 48개 중 40개만 받았습니다. 이제 파일을 열기 전에 두 이름과 공유 면 수를 밝히는 `ValueError`를 냅니다. 면을 두 이름 모두에 쓰는 방법은 재 보고 버렸습니다. 그런 파일은 `Mesh3D.check()`에서 실패하고(면 하나에 태그 둘), Gmsh 4.15.2가 다시 저장하면 면이 중복되거나 빠집니다. 모서리에서만 만나는 절점 집합과 전에 쓰이던 모든 메시는 전과 바이트 단위로 같게 쓰입니다. [galerkin](packages/galerkin/overview.md)
