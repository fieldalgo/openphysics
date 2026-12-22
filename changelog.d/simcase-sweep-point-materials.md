# Changed

## English

- `simcase`: **`sweep_point` takes a scalar property of a material record, `materials.<material>.<property>`.** The property must be a quantity text or a number that a physics kind of the document reads as a material property. A library reference, a table, a model, an annotated value, the record itself and a key no kind reads are refused by name. Before, every `materials` path was refused. `simcase.optimize` still refuses a material path as a design variable. [Sweep point](docs/packages/simcase/sweep_point.md#which-leaf-the-path-rule).

## 한국어

- `simcase`: **`sweep_point`가 재료 레코드의 스칼라 물성 `materials.<material>.<property>`를 받습니다.** 그 물성은 문서의 물리 종류가 재료 물성으로 읽는 물리량 텍스트나 수여야 합니다. 라이브러리 참조, 표, 모델, 주석이 붙은 값, 레코드 자체, 어느 종류도 읽지 않는 키는 이름을 밝혀 거부합니다. 전에는 `materials` 경로를 모두 거부했습니다. `simcase.optimize`는 여전히 재료 경로를 설계 변수로 받지 않습니다. [스윕 점](packages/simcase/sweep_point.md#어느-잎인가-경로-규칙).
