# Added

## English

- `galerkin`: **`galerkin.state_space_export`, state-space models as files and FMUs.** `save_state_space` and `load_state_space` write and read NumPy and MATLAB archives bit for bit, without running code from a file. `export_fmu` writes an FMI 3.0 Co-Simulation unit with C sources whose steps are exact for inputs held constant; compiled C is not verified on Windows. [Files and FMUs](docs/packages/galerkin/state_space_export.md).

## 한국어

- `galerkin`: **상태 공간 모델을 파일과 FMU로 만드는 `galerkin.state_space_export`.** `save_state_space`와 `load_state_space`는 NumPy와 MATLAB 파일을 비트까지 똑같이 쓰고 읽으며 파일 안의 코드를 실행하지 않습니다. `export_fmu`는 C 소스로 된 FMI 3.0 Co-Simulation FMU를 만들고, 일정한 입력에 대해 각 단계가 정확합니다. 컴파일한 C는 Windows에서 확인하지 않았습니다. [파일과 FMU](packages/galerkin/state_space_export.md).
