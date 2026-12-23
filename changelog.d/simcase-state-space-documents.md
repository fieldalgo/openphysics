# Added

## English

- `simcase`: **state-space models from a document, `thermal.state_space3d`.** Name the inputs (heat rates, fluxes, sources, ambient temperatures), the outputs (temperatures at points, means of faces and regions) and the time range, and get a small model of the 3D body as a NumPy archive, a MATLAB file or an FMU. Example: `state_space_chip_plate`. The warnings of the run travel inside the model files, with the reasons that acknowledge them. Nonlinear conditions and meshes above 50,000 nodes are refused before any solve.
- `simcase`: **`mechanics.state_space3d`, the same for vibrating parts.** Name rigid interfaces, tractions, body forces and displacements, and give the highest frequency you need; the run finds how many modes that takes. Quadratic elements are the default. Warnings: `W-P1-LOCKING`, and the new `W-FREQUENCY-ROUNDING`, `W-MODEL-ERROR` and `W-NO-EFFECT` (an input or output that supports hold; also in heat models, at fixed temperatures). Example: `state_space_arm`. See [state-space models from documents](docs/packages/simcase/state_space3d.md).
- `simcase`: `python -m simcase state-space RESULTS --format fmu` writes the model of a saved result in another format, without reducing the mesh again.
- `simcase`: Studio's 3D page sets up, runs and shows both state-space kinds as a **Reduced model**, in English and Korean: the warnings in full, a table of estimated errors, curves of every pair of input and output, a field per input, and the three model files. `simcase.solve_state_space3d` and `check_state_space3d` work on a mesh you give.
- `galerkin`: state-space models carry `notes`, texts such as warnings that are saved in their files and in the description of an FMU.

## 한국어

- `simcase`: **문서로 만드는 상태 공간 모델 `thermal.state_space3d`.** 입력(열률, 열유속, 열원, 주위 온도), 출력(점의 온도, 면과 영역의 평균 온도)과 시간 범위를 적으면 3D 물체의 작은 모델을 NumPy 파일, MATLAB 파일, FMU로 얻습니다. 예제는 `state_space_chip_plate`입니다. 실행에서 나온 경고는 인정한 이유와 함께 모델 파일 안에 들어갑니다. 비선형 조건과 절점이 50,000개를 넘는 메시는 풀기 전에 거부합니다.
- `simcase`: **진동하는 부품에는 `mechanics.state_space3d`.** 강체 인터페이스, 표면 힘, 체적력, 변위에 이름을 붙이고 필요한 가장 높은 진동수를 주면, 필요한 모드 수는 실행이 찾습니다. 기본은 2차 요소입니다. 경고는 `W-P1-LOCKING`과 새로 만든 `W-FREQUENCY-ROUNDING`, `W-MODEL-ERROR`, `W-NO-EFFECT`(지지에 잡힌 입력이나 출력. 열 모델에서는 고정 온도에 잡힌 것)입니다. 예제는 `state_space_arm`입니다. [문서로 만드는 상태 공간 모델](packages/simcase/state_space3d.md)을 보십시오.
- `simcase`: `python -m simcase state-space RESULTS --format fmu`로 저장한 결과의 모델을 메시를 다시 축소하지 않고 다른 형식으로 씁니다.
- `simcase`: Studio의 3D 화면에서 두 상태 공간 유형을 **축소 모델**로 만들고 실행하고 볼 수 있습니다(영어와 한국어). 경고 전문, 추정 오차의 표, 입력과 출력의 쌍마다 곡선, 입력마다 장 하나, 모델 파일 셋을 줍니다. `simcase.solve_state_space3d`와 `check_state_space3d`는 주어진 메시 위에서 동작합니다.
- `galerkin`: 상태 공간 모델에 `notes`를 붙일 수 있습니다. 경고와 같은 글이며, 모델의 파일과 FMU의 설명에 함께 저장됩니다.
