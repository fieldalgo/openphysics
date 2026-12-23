# Fixed

## English

- `simcase`: **`run --strict` now ends with exit code 3 for every unacknowledged warning the run itself adds.** Before, a warning found while meshing, solving or checking the result was caught for one code only (`W-P1-LOCKING`), and a multiphysics run was not checked at all. Runs that passed `--strict` with such a warning now end with 3; their results are still written. [Diagnostics](docs/packages/simcase/document_format.md#diagnostics).
- `simcase`: **Every physics type takes `accept` in its entry.** `physics.<name>.accept: {"<code>": "<reason>"}` acknowledges the warnings that entry raises before, during and after its solve. Before, three types took it and the others refused the key.
- `simcase`: `optimize` and `uncertainty` take `--strict` with the same rule, and list the unacknowledged warnings of their runs. The MCP tool `simcase_optimize` takes `strict`.
- `simcase`: The large-sliding warning of `mechanics.contact2d`, the warnings of `flow.thin_film2d` (`W-THIN-FILM`) and the cell Péclet warning of `species.transport2d` (`W-CELL-PECLET-UNSTABILIZED`) are now coded diagnostics.

## 한국어

- `simcase`: **`run --strict`가 실행 중에 새로 난 인정하지 않은 경고 모두에 종료 코드 3을 냅니다.** 전에는 메시 생성, 해석, 결과 확인에서 나는 경고 가운데 코드 하나(`W-P1-LOCKING`)만 잡았고, 다중물리 실행은 전혀 확인하지 않았습니다. 그런 경고가 있어도 `--strict`를 통과하던 실행은 이제 3으로 끝나며, 결과는 그대로 씁니다. [진단](packages/simcase/document_format.md#진단).
- `simcase`: **모든 물리 종류가 항목 안의 `accept`를 받습니다.** `physics.<name>.accept: {"<코드>": "<이유>"}`는 그 항목이 해석 전, 해석 중, 해석 후에 내는 경고를 인정합니다. 전에는 세 종류만 받았고 나머지는 이 키를 거부했습니다.
- `simcase`: `optimize`와 `uncertainty`도 같은 규칙의 `--strict`를 받고, 실행에서 난 인정하지 않은 경고를 나열합니다. MCP 도구 `simcase_optimize`는 `strict`를 받습니다.
- `simcase`: `mechanics.contact2d`의 큰 미끄럼 경고, `flow.thin_film2d`의 경고(`W-THIN-FILM`), `species.transport2d`의 셀 Péclet 경고(`W-CELL-PECLET-UNSTABILIZED`)가 이제 코드가 있는 진단입니다.
