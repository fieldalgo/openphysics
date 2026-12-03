# Fixed

## English

- `simcase`: **Studio's optical run refuses, before any solve, a document whose physics it cannot show.** A `thermal.steady3d` document posted to `/api/run` was accepted and solved in full. Its job then ended "Studio failed unexpectedly", because the run reads an optical result. The route now asks the physics registry whether the document's kind returns an optical result, so a kind added later is covered without being named. If not, it answers 400 before a job exists, coded `E-CONTRACT` at `physics.<name>.type`. A kind the Studio 3D run takes (`thermal.steady3d`) is sent to the 3D model (*thermal.steady3d runs as a 3D model in Studio (Model library, 3D models) or through Python and the CLI; a run here shows Optical waveguide results only*). Any other such kind is sent to Python and the CLI. The kinds refused before keep their words.

## 한국어

- `simcase`: **Studio의 광학 실행은 보여 줄 수 없는 물리의 문서를 풀기 전에 거부합니다.** `/api/run`에 보낸 `thermal.steady3d` 문서는 받아들여져 끝까지 풀렸습니다. 그 뒤 실행이 광학 결과를 읽기 때문에 작업이 "Studio failed unexpectedly"로 끝났습니다. 이제 경로는 문서의 종류가 광학 결과를 내는지 물리 registry에 묻습니다. 그래서 나중에 더한 종류도 이름을 적지 않고 다룹니다. 아니면 작업을 만들기 전에 `physics.<name>.type`의 `E-CONTRACT`를 붙여 400으로 답합니다. Studio 3D 실행이 받는 종류(`thermal.steady3d`)는 3D 모델로 안내하고(*thermal.steady3d runs as a 3D model in Studio (Model library, 3D models) or through Python and the CLI; a run here shows Optical waveguide results only*), 그 밖의 이런 종류는 Python과 CLI로 안내합니다. 예전에 거부하던 종류의 문구는 그대로입니다.
