# Fixed

## English

- `gmshio`: **`Mesh.physical_tag` says why a name is ambiguous.** A name given to two physical groups of the same dimension was reported as "used in several dimensions; pass dim=", although passing `dim=` did not help; `to_fem2d` and `to_fem3d` failed with that message on such a file. It now raises `ValueError` naming the dimension and the tags. A name used once in each of several dimensions still raises `KeyError` asking for `dim=`, and the message now names the dimensions. Every lookup that succeeded before returns the same tag, and `to_fem2d`/`to_fem3d` results are unchanged. [gmshio](docs/packages/gmshio/overview.md#usage)

## 한국어

- `gmshio`: **`Mesh.physical_tag`가 이름이 모호한 이유를 밝힙니다.** 같은 차원의 두 physical 그룹이 한 이름을 가지면 "여러 차원에서 쓰임; dim=을 주라"고 했지만 `dim=`을 줘도 소용이 없었고, 그런 파일에서 `to_fem2d`와 `to_fem3d`도 이 메시지로 실패했습니다. 이제 그 차원과 태그들을 밝히는 `ValueError`를 냅니다. 여러 차원에서 한 번씩 쓰인 이름은 여전히 `dim=`을 요구하는 `KeyError`를 내며, 메시지가 그 차원들을 밝힙니다. 전에 성공한 조회는 모두 같은 태그를 돌려주고 `to_fem2d`/`to_fem3d`의 결과도 같습니다. [gmshio](packages/gmshio/overview.md#사용법)
