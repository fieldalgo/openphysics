# Changed

## English

- `simcase`: **`simcase run --strict` now ends with exit code 3 for every warning that the mesh or the solve raises**, unless `accept` acknowledges it. It used to look for the codes of a list, so that others ended with 0, `W-ENERGY-BALANCE`, `W-LAMINAR-LIMIT`, `W-PRESCRIBED-FLOW` and `W-RESOLUTION` among them, and so did every warning of a multiphysics run. The results are written as before, and without `--strict` the exit codes do not change. **Two documents of `examples/simcase/` now end with 3 under `--strict`:** `conjugate_block_duct3d` (`W-TEMPERATURE-OUTSIDE-DATA`) and `phase_field_edge_crack` (`W-RESOLUTION`). The physics entry of every type now takes `accept` for the warnings of its run; an `accept` that no warning needed is reported as `I-ACCEPT-UNUSED`. `simcase.cli.LATE_WARNINGS` is removed. [Severities and exit codes](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **이제 `simcase run --strict`는 메시나 풀이에서 나온 모든 경고에 종료 코드 3을 냅니다.** `accept`로 확인한 경고는 제외합니다. 지금까지는 목록에 든 코드만 보아 나머지는 0으로 끝났습니다. `W-ENERGY-BALANCE`, `W-LAMINAR-LIMIT`, `W-PRESCRIBED-FLOW`, `W-RESOLUTION` 등이 그랬고, 여러 물리를 담은 문서의 경고도 모두 그랬습니다. 결과는 전처럼 저장되고, `--strict` 없이 돌리면 종료 코드가 달라지지 않습니다. **`examples/simcase/`의 문서 둘이 이제 `--strict`에서 3으로 끝납니다:** `conjugate_block_duct3d`(`W-TEMPERATURE-OUTSIDE-DATA`)와 `phase_field_edge_crack`(`W-RESOLUTION`). 모든 종류의 물리 항목이 이제 그 실행의 경고에 대한 `accept`를 받고, 필요한 경고가 없었던 `accept`는 `I-ACCEPT-UNUSED`로 알립니다. `simcase.cli.LATE_WARNINGS`는 없앴습니다. [심각도와 종료 코드](packages/simcase/document_format.md).
