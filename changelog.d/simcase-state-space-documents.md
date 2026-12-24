# Added

## English

- `simcase`: **state-space models from a document, `thermal.state_space3d`.** Name the inputs (heat rates, fluxes, sources, ambient temperatures), the outputs (temperatures at points, means of faces and regions) and the time range, and get a small model of the 3D body as a NumPy archive, a MATLAB file or an FMU. Example: `state_space_chip_plate`. The warnings of the run travel inside the model files, with the reasons that acknowledge them. Nonlinear conditions and meshes above 50,000 nodes are refused before any solve. See [state-space models from documents](docs/packages/simcase/state_space3d.md).
- `galerkin`: state-space models carry `notes`, texts such as warnings that are saved in their files and in the description of an FMU.

## 한국어

- `simcase`: **문서로 만드는 상태 공간 모델 `thermal.state_space3d`.** 입력(열률, 열유속, 열원, 주위 온도), 출력(점의 온도, 면과 영역의 평균 온도)과 시간 범위를 적으면 3D 물체의 작은 모델을 NumPy 파일, MATLAB 파일, FMU로 얻습니다. 예제는 `state_space_chip_plate`입니다. 실행에서 나온 경고는 인정한 이유와 함께 모델 파일 안에 들어갑니다. 비선형 조건과 절점이 50,000개를 넘는 메시는 풀기 전에 거부합니다. [문서로 만드는 상태 공간 모델](packages/simcase/state_space3d.md)을 보십시오.
- `galerkin`: 상태 공간 모델에 `notes`를 붙일 수 있습니다. 경고와 같은 글이며, 모델의 파일과 FMU의 설명에 함께 저장됩니다.
