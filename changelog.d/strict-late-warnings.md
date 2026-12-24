# Fixed

## English

- `simcase`: **`run --strict` now ends with exit code 3 for every unacknowledged warning the run itself adds.** Before, a warning found while meshing, solving or checking the result was caught for one code only (`W-P1-LOCKING`), and a multiphysics run was not checked at all. Runs that passed `--strict` with such a warning now end with 3; their results are still written. Without `--quiet`, `run` prints those warnings, with or without `--strict`. [Diagnostics](docs/packages/simcase/document_format.md#diagnostics).
- `simcase`: **Every physics type takes `accept` in its entry.** `physics.<name>.accept: {"<code>": "<reason>"}` acknowledges the warnings that entry raises before, during and after its solve. Before, three types took it and the others refused the key.
- `simcase`: `optimize` and `uncertainty` take `--strict` with the same rule, and list the unacknowledged warnings of their runs. The MCP tool `simcase_optimize` takes `strict`.
- `simcase`: The large-sliding warning of `mechanics.contact2d`, the warnings of `flow.thin_film2d` (`W-THIN-FILM`) and the cell Péclet warning of `species.transport2d` (`W-CELL-PECLET-UNSTABILIZED`) are now coded diagnostics.
- `simcase`: **Every warning of an engine now has a code.** What a solver or a library under it gives as a plain Python warning becomes a diagnostic of the run: `W-ROTOR-STEP`, `W-LENGTH-SCALE`, `W-STATIC-MODES`, or `W-ENGINE` for any other. `--strict` counts them, and they are still shown as Python warnings. An `accept` for `W-ENGINE` names each warning by its class or a part of its text.
- `galerkin`: The two step warnings of a transient `solve_tertiary_current_distribution` have classes, `StepHalvesWarning` and `NegativeConcentrationStepWarning`; both are still `UserWarning`s.
- `simcase`: Every value of a document takes `accept`. Vectors, arrays and component objects had no place for it, so a document with, say, a very small gravity component could never pass `--strict`. Write `{"value": [...], "accept": {...}}` around the whole value.

## 한국어

- `simcase`: **`run --strict`가 실행 중에 새로 난 인정하지 않은 경고 모두에 종료 코드 3을 냅니다.** 전에는 메시 생성, 해석, 결과 확인에서 나는 경고 가운데 코드 하나(`W-P1-LOCKING`)만 잡았고, 다중물리 실행은 전혀 확인하지 않았습니다. 그런 경고가 있어도 `--strict`를 통과하던 실행은 이제 3으로 끝나며, 결과는 그대로 씁니다. `--quiet`가 아니면 `run`은 `--strict`가 있든 없든 그 경고를 출력합니다. [진단](packages/simcase/document_format.md#진단).
- `simcase`: **모든 물리 종류가 항목 안의 `accept`를 받습니다.** `physics.<name>.accept: {"<코드>": "<이유>"}`는 그 항목이 해석 전, 해석 중, 해석 후에 내는 경고를 인정합니다. 전에는 세 종류만 받았고 나머지는 이 키를 거부했습니다.
- `simcase`: `optimize`와 `uncertainty`도 같은 규칙의 `--strict`를 받고, 실행에서 난 인정하지 않은 경고를 나열합니다. MCP 도구 `simcase_optimize`는 `strict`를 받습니다.
- `simcase`: `mechanics.contact2d`의 큰 미끄럼 경고, `flow.thin_film2d`의 경고(`W-THIN-FILM`), `species.transport2d`의 셀 Péclet 경고(`W-CELL-PECLET-UNSTABILIZED`)가 이제 코드가 있는 진단입니다.
- `simcase`: **엔진의 모든 경고에 코드가 있습니다.** 해석기나 그 아래 라이브러리가 Python 경고로만 내던 것이 실행의 진단이 됩니다. `W-ROTOR-STEP`, `W-LENGTH-SCALE`, `W-STATIC-MODES`이고 그 밖의 것은 `W-ENGINE`입니다. `--strict`가 이들을 세며, Python 경고로도 그대로 보입니다. `W-ENGINE`의 `accept`는 경고마다 클래스나 글의 일부로 지정합니다.
- `galerkin`: 과도 `solve_tertiary_current_distribution`의 단계 경고 두 가지에 클래스 `StepHalvesWarning`과 `NegativeConcentrationStepWarning`이 생겼습니다. 둘 다 여전히 `UserWarning`입니다.
- `simcase`: 문서의 모든 값이 `accept`를 받습니다. 전에는 벡터, 배열, 성분 객체에 둘 자리가 없어서, 예를 들어 중력 성분이 매우 작은 문서는 `--strict`를 통과할 수 없었습니다. 값 전체를 `{"value": [...], "accept": {...}}`로 감싸십시오.
