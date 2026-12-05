# Fixed

## English

- `gmshio`: **`Mesh.physical_tag` and `Mesh.cells_in` refuse arguments of the wrong type.** A `name` that is not a `str` now raises `TypeError` naming the method, the type and the value; before, `physical_tag(1)` raised `KeyError` saying there was no physical group named 1. `physical_tag` also raises `TypeError` for a `dim` that is neither an integer (NumPy integers count, booleans do not) nor `None`; before, `dim=1.0` and `dim=True` matched dimension 1 and `dim="1"` matched nothing. Every lookup with a `str` name and an integer or `None` dimension returns what it did before, and `to_fem2d`/`to_fem3d` results are unchanged. [gmshio](docs/packages/gmshio/overview.md#usage)

## 한국어

- `gmshio`: **`Mesh.physical_tag`와 `Mesh.cells_in`이 타입이 틀린 인자를 거부합니다.** `str`이 아닌 `name`은 이제 메서드, 타입, 값을 밝히는 `TypeError`를 냅니다. 전에는 `physical_tag(1)`이 1이라는 physical 그룹이 없다는 `KeyError`를 냈습니다. `physical_tag`는 정수(NumPy 정수 포함, 불리언 제외)도 `None`도 아닌 `dim`에도 `TypeError`를 냅니다. 전에는 `dim=1.0`과 `dim=True`가 1차원과 맞았고 `dim="1"`은 아무것과도 맞지 않았습니다. `str` 이름과 정수 또는 `None` 차원으로 찾으면 전과 같은 값을 돌려주며, `to_fem2d`/`to_fem3d` 결과도 그대로입니다. [gmshio](packages/gmshio/overview.md#사용법)
