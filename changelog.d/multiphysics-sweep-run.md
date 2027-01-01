# Added

## English

- `simcase`: a multiphysics document with `study.type: "sweep"` runs. One quantity of one physics entry, such as the voltage of a 2D or 3D chain of conduction, heat and thermal stress, or the wavelength of heat → optical modes, takes up to 1,000 values. Each point is the single document with that value, its arrays bit for bit, in a folder `point_<k>/`; `summary.json` and `sweep.csv` list the points with their numbers. A point that fails is recorded as `refused` and the next one runs (exit code 2). `simcase run` and `multiphysics.run(doc, outdir=…)` keep no point in memory, and physics that the value does not reach are solved once. A sweep of a chain's member was refused when read, and any other when run. Modes are not matched between points (`I-MODES-NOT-MATCHED`): `study.tracking` and a swept choice (an enum), which were read and never ran, are now refused. See [the multiphysics page](docs/packages/simcase/multiphysics_document.md#sweeps-one-value-several-points).

## 한국어

- `simcase`: `study.type: "sweep"`인 다중물리 문서를 실행합니다. 물리 항목 하나의 양 하나(전기전도, 열, 열응력으로 된 2D나 3D 사슬의 전압, 열 → 광 모드의 파장 등)에 값을 1,000개까지 줍니다. 각 지점은 그 값을 적은 단일 문서이고(배열이 비트까지 같음) `point_<k>/` 폴더에 있습니다. `summary.json`과 `sweep.csv`에 지점과 그 숫자가 있습니다. 실패한 지점은 `refused`로 적고 다음 지점을 풉니다(종료 코드 2). `simcase run`과 `multiphysics.run(doc, outdir=…)`은 지점을 메모리에 쌓지 않고, 값이 닿지 않는 물리는 한 번만 풉니다. 전에는 사슬 구성원의 sweep은 읽을 때, 나머지는 실행할 때 거부했습니다. 지점 사이에 모드를 짝짓지 않습니다(`I-MODES-NOT-MATCHED`). 읽기만 하고 실행된 적이 없던 `study.tracking`과 선택지(enum) sweep은 이제 거부합니다. [다중물리 쪽](packages/simcase/multiphysics_document.md#sweep-값-하나-여러-지점)을 보십시오.
