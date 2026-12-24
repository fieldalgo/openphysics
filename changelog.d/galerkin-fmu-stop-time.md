# Fixed

## English

- `galerkin`: **an exported FMU keeps to the stop time.** The standard says that a step past the stop time a tool has set returns an error; the units of `export_fmu` went on. They now refuse it, with room for the rounding of added step sizes. Export a unit again to get this. [State-space models as files and FMUs](docs/packages/galerkin/state_space_export.md#functional-mock-up-units).

## 한국어

- `galerkin`: **내보낸 FMU가 종료 시각을 지킵니다.** 표준에 따르면 도구가 정한 종료 시각을 넘는 단계는 오류를 돌려주어야 하는데 `export_fmu`의 FMU는 계속 계산했습니다. 이제 거부하며, 간격을 더할 때 생기는 반올림은 봐줍니다. 이미 만든 FMU는 다시 내보내십시오. [상태 공간 모델의 파일과 FMU](packages/galerkin/state_space_export.md#fmu).
