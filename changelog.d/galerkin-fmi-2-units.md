# Added

## English

- `galerkin`, `simcase`: **state-space models as FMI 2.0 units.** `export_fmu(..., version="2.0")` and `python -m simcase state-space RESULT --format fmu --fmi 2.0` write a Co-Simulation unit for tools that do not read FMI 3.0, with C sources, no binaries and a note on how to compile it. It computes the same bits as the unit of FMI 3.0, which stays the default. It was tried in FMPy only. [State-space models as files and FMUs](docs/packages/galerkin/state_space_export.md#functional-mock-up-units).

## 한국어

- `galerkin`, `simcase`: **상태 공간 모델을 FMI 2.0 FMU로도 만듭니다.** `export_fmu(..., version="2.0")`와 `python -m simcase state-space RESULT --format fmu --fmi 2.0`은 FMI 3.0을 읽지 못하는 도구를 위해 C 소스와 컴파일 방법을 넣고 실행 파일은 없는 Co-Simulation FMU를 씁니다. 기본값인 FMI 3.0 FMU와 비트까지 같은 값을 냅니다. FMPy에서만 시험했습니다. [상태 공간 모델의 파일과 FMU](packages/galerkin/state_space_export.md#fmu).
