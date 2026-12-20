# Fixed

## English

- `simcase`: **`simcase explain --json` writes a complex value as `{"re": .., "im": ..}`.** A document whose inputs resolve to a complex number, such as a `relative_permeability` (its default included), made the command fail with a `TypeError`; the shipped `coil_cylinder_impedance.json` example was one. The text output and every other value are unchanged.

## 한국어

- `simcase`: **`simcase explain --json`이 복소수 값을 `{"re": .., "im": ..}`로 씁니다.** 입력이 복소수로 풀리는 문서(기본값을 포함한 `relative_permeability` 등)에서는 이 명령이 `TypeError`로 실패했습니다. 함께 배포하는 `coil_cylinder_impedance.json` 예제가 그랬습니다. 텍스트 출력과 다른 값은 바뀌지 않습니다.
