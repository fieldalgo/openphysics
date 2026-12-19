# Added

## English

- `simcase`: **Studio's 3D run takes `mechanics.elasticity3d` and `mechanics.modes3d` documents.** The run route meshes and solves a structure (supports, traction, gauge pressure, body force) or a natural frequency search on the same kept mesh as the heat kinds, and answers its values, the surface, a cut, a probe, the CSV exports and a record (`mechanics-elasticity3d-run-v1`, `mechanics-modes3d-run-v1`). The route's displacement, stress and reactions, and its frequencies, mode shapes and residuals, equal `simcase.run` on the same document bit for bit. A natural frequency answer is of one mode (`mode`, 1 to the mode count), its shape mass-normalised and shown as "relative", never in metres, and `frequencies.csv` lists every mode. Missing elastic properties or mass density, a Poisson ratio outside (−1, 0.5), loose supports and the engine's size bound are refused in named words before the solve. [Studio 3D](docs/packages/simcase/studio_3d.md#structure-and-natural-frequencies).

## 한국어

- `simcase`: **Studio 3D 실행이 `mechanics.elasticity3d`와 `mechanics.modes3d` 문서를 받습니다.** 실행 경로가 열 종류와 같은 보관 메시에서 구조(지지, 표면력, 게이지 압력, 체적력)나 고유진동수 탐색을 메시·풀이하고, 값·표면·단면·탐침·CSV 내보내기·기록(`mechanics-elasticity3d-run-v1`, `mechanics-modes3d-run-v1`)을 답합니다. 경로의 변위·응력·반력과 진동수·모드 모양·잔차는 같은 문서의 `simcase.run`과 비트 단위로 같습니다. 고유진동수 답은 한 모드(`mode`, 1부터 모드 수까지)의 것이며, 모양은 질량 정규화라 미터가 아닌 "relative"로 보입니다. `frequencies.csv`는 모든 모드를 나열합니다. 탄성 물성이나 밀도가 없거나, 푸아송 비가 (−1, 0.5) 밖이거나, 지지가 느슨하거나, 엔진의 크기 한도를 넘으면 풀이 전에 이름 있는 말로 거부합니다. [Studio 3D](packages/simcase/studio_3d.md#구조와-고유진동수).
