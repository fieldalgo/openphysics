# Changed

## English

- `simcase`, `physmat`: **refusals of common first mistakes say what to write.** `"80 C"` for a temperature suggests `degC`; an unknown material suggests only library names the physics takes, and `physmat:Cu` in steady heat names `physmat:copper`; a missing `prescribed_temperature` says that `{}` is allowed when convection sets the temperature; a wavelength outside a material's data no longer names a Python switch that a document does not have; and `run` given a dict or a path raises a `TypeError` that names `Document.from_dict` and `Document.load`, not an `AttributeError`. What is accepted is unchanged. [Document format](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`, `physmat`: **처음 하기 쉬운 실수의 거부 문구가 무엇을 써야 하는지 알려 줍니다.** 온도에 `"80 C"`를 쓰면 `degC`를 제안하고, 모르는 재료에는 그 물리가 받는 라이브러리 이름만 제안하며, 정상 열의 `physmat:Cu`는 `physmat:copper`를 알려 줍니다. `prescribed_temperature`가 빠졌으면 대류가 온도를 정할 때 `{}`를 쓸 수 있다고 알립니다. 재료 자료 밖의 파장은 문서에 없는 Python 옵션을 더는 권하지 않습니다. `run`에 dict나 경로를 주면 `AttributeError`가 아니라 `Document.from_dict`와 `Document.load`를 알려 주는 `TypeError`를 냅니다. 받아들이는 입력은 그대로입니다. [문서 형식](packages/simcase/document_format.md).
