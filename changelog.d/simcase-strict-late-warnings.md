# Changed

## English

- `simcase`: **`simcase run --strict` now ends with exit code 3 for every warning that the mesh or the solve raises**, unless `accept` acknowledges it. Thirteen warnings used to end with 0: `W-ACTUATION-ABOVE-LIMIT`, `-CORNERS`, `-EARLY-INSTABILITY`, `-MESH-MODES` and `-NEAR-LIMIT`, `W-FILTER-RADIUS`, `W-ITERATION-LIMIT`, `W-LAMINAR-LIMIT`, `W-NEGATIVE-CONCENTRATION`, `W-PIECE-DROPPED`, `W-PRESCRIBED-FLOW`, `W-SHAPE-DROPPED` and `W-TRACE-LIMITED`, and every warning of a multiphysics run. The results are written as before, and without `--strict` nothing changes. The physics entries of flow, electrochemistry, electrostatic actuation, 2D topology optimization and tracing documents now take `accept`. [Severities and exit codes](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **이제 `simcase run --strict`는 메시나 풀이에서 나온 모든 경고에 종료 코드 3을 냅니다.** `accept`로 확인한 경고는 제외합니다. 경고 13가지는 지금까지 0으로 끝났습니다: `W-ACTUATION-ABOVE-LIMIT`, `-CORNERS`, `-EARLY-INSTABILITY`, `-MESH-MODES`, `-NEAR-LIMIT`, `W-FILTER-RADIUS`, `W-ITERATION-LIMIT`, `W-LAMINAR-LIMIT`, `W-NEGATIVE-CONCENTRATION`, `W-PIECE-DROPPED`, `W-PRESCRIBED-FLOW`, `W-SHAPE-DROPPED`, `W-TRACE-LIMITED`. 여러 물리를 담은 문서의 경고도 그랬습니다. 결과는 전처럼 저장되고, `--strict` 없이 돌리면 달라지는 것이 없습니다. 유동, 전기화학, 정전 구동, 2D 위상 최적화, 추적 문서의 물리 항목이 이제 `accept`를 받습니다. [심각도와 종료 코드](packages/simcase/document_format.md).
