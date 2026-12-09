# Added

## English

- `simcase`: **The CAD stage 4 acceptance cases on planar geometry now run.** `tests/simcase/test_cad_analysis_runner.py` runs each wired case of the pre-registered corpus as `test_case[<ID>]`: the document steps with Studio's own editing operations, meshing and heat through Studio's routes with the pinned worker, and every expected value from the corpus at its registered tolerance. 27 cases are wired: plane meshes and their exact measures, two bodies with a bonded or separated contact, unit changes, version 4 and 5 runs and their run material, series walls, a source in one body, convection, heat flux, range refusals, face-local sizes, the refusals and their order, mesh reuse and current or earlier results, version 6 reading of the stage 3 fixtures, unnamed faces, saved version 5 results and the heat balance of every run. The cases on curved geometry wait for the quality refusals of curved meshes. [CAD analysis meshes and steady heat acceptance](docs/packages/simcase/cad_analysis_acceptance.md).

## 한국어

- `simcase`: **평면 기하의 CAD 4단계 수용 사례를 이제 실행합니다.** `tests/simcase/test_cad_analysis_runner.py`가 미리 등록한 모음의 연결된 사례를 `test_case[<ID>]`로 실행합니다. 문서 단계는 Studio의 편집 연산으로, 메시와 열해석은 고정한 작업기와 Studio 경로로 실행하고, 모든 기대값을 모음에 등록한 허용 오차로 확인합니다. 연결한 사례는 27개입니다: 평면 메시와 정확한 측정값, 접합·분리 접촉이 있는 두 바디, 단위 변경, 버전 4·5 실행과 실행 재료, 직렬 벽, 한 바디의 열원, 대류, 열유속, 범위 거부, 면 국부 크기, 거부와 그 순서, 메시 재사용과 현재·이전 결과, 3단계 픽스처의 버전 6 읽기, 이름 없는 면, 저장된 버전 5 결과, 모든 실행의 열 수지. 곡면 기하 사례는 곡면 메시의 품질 거부를 기다립니다. [CAD 해석용 메시와 정상 열해석 수용 기준](packages/simcase/cad_analysis_acceptance.md).
