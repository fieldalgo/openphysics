# Changed

## English

- `simcase`: **Studio 3D: a fixed temperature's generated name is never renumbered (experimental).**
  - A new feature of several faces is named `fixed_temperature_N`: N is the feature's number when that name is unused, otherwise one more than the largest number in use (no more `fixed_temperature_2_2`); and deleting a feature renames nothing, so kept runs and Compare keep matching the same boundary by its name.
  - Results name the feature in that run's document beside the key (*Heat rate through Fixed temperature 1 (fixed_temperature_2)*), and the feature's page shows *Key: fixed_temperature_2*.

  [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D: 고정 온도의 생성된 이름은 다시 매기지 않습니다(실험적).**
  - 여러 면의 새 특징은 `fixed_temperature_N`이라 불리며, N은 그 이름을 쓰지 않으면 특징의 번호, 그렇지 않으면 쓰는 것 중 가장 큰 번호보다 하나 큰 수입니다(`fixed_temperature_2_2`는 더 없음). 특징을 지워도 이름을 바꾸지 않으므로 보관한 실행과 Compare가 계속 같은 경계를 이름으로 맞춥니다.
  - 결과는 키 옆에 그 실행의 문서에서의 특징을 밝히고(*Heat rate through Fixed temperature 1 (fixed_temperature_2)*), 특징 페이지는 *Key: fixed_temperature_2*를 보입니다.

  [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
