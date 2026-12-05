# Fixed

## English

- `meshine`: **`write_msh(..., interfaces=True)` refuses an interface name that another surface group already has.** An interface `(a, b)` is written as the surface group `"a|b"`, so a boundary tag `"a|b"`, or two interfaces such as `("a", "b|c")` and `("a|b", "c")`, put two groups under one name. Read back, `gmshio.to_fem3d` failed with a `KeyError` that blamed several dimensions and `galerkin.read_msh` kept one group's nodes and lost the other's. `write_msh` now raises `ValueError` naming both sources and the name, and writes nothing. A `|` inside a region or boundary name stays accepted when the joined name is unique: no reader splits the name, and such a group comes back whole. Files for every other mesh are byte for byte as before, with and without `interfaces=True`. [meshine](docs/packages/meshine/overview.md#tetrahedral-mesh-contract)

## 한국어

- `meshine`: **`write_msh(..., interfaces=True)`가 다른 surface 그룹이 이미 가진 인터페이스 이름을 거부합니다.** 인터페이스 `(a, b)`는 surface 그룹 `"a|b"`로 쓰이므로, 경계 태그 `"a|b"`나 `("a", "b|c")`·`("a|b", "c")` 같은 두 인터페이스는 두 그룹을 한 이름 아래 두었습니다. 다시 읽으면 `gmshio.to_fem3d`는 여러 차원을 탓하는 `KeyError`로 실패했고 `galerkin.read_msh`는 한 그룹의 노드만 남기고 다른 그룹을 잃었습니다. 이제 `write_msh`는 두 출처와 이름을 밝히는 `ValueError`를 내고 아무것도 쓰지 않습니다. 이어 붙인 이름이 겹치지 않으면 영역·경계 이름 안의 `|`는 계속 받아들입니다. 이 이름을 나누는 리더가 없고, 그런 그룹은 온전히 돌아옵니다. 그 밖의 모든 메시의 파일은 `interfaces=True`든 아니든 바이트 단위로 전과 같습니다. [meshine](packages/meshine/overview.md#사면체-메시-계약)
