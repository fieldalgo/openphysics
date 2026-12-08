# Fixed

## English

- `simcase` Studio: **a saved multiphysics-view session with a radiation or natural convection heat run opens again.** A one-physics steady heat model with a nonempty `radiation` or `natural_convection` runs in the multiphysics view with the result `thermal.steady2d-result-v5` or `thermal.steady2d-regions-result-v3`; a session file holding such a run was written but refused when opened (“… which this Studio does not read.”). The session reader now opens these two results, and it refuses a run whose result does not match its model's keys by name. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` Studio: **복사나 자연대류 열 실행이 든 다중물리 보기 세션을 다시 열 수 있습니다.** 비어 있지 않은 `radiation`이나 `natural_convection`이 있는 물리 하나인 정상 열 모델은 다중물리 보기에서 결과 `thermal.steady2d-result-v5`나 `thermal.steady2d-regions-result-v3`로 실행됩니다. 그런 실행을 담은 세션 파일은 써지지만 열 때 거부되었습니다(“… which this Studio does not read.”). 이제 세션 읽기가 두 결과를 열고, 결과가 모델의 키와 맞지 않는 실행은 이름을 밝혀 거부합니다. [작업공간](packages/simcase/workspace.md).
