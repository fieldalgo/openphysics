# Added

## English

- `simcase` Studio: **absolute caps on a 3D thermal stress run under the engine's bound.** Studio's card 1 at 9.5 µm and the bound's compact cube on the meshloom and extrude routes, each as Studio runs it and with the iteration off, must peak at 4,096 MiB or less and finish within 1,800 s through `POST /api/model3d/run` (registered before measuring; all six hold, the largest at 3,958.1 MiB). The main-only job `studio-stress3d-caps` checks them on every main push.

  [3D view, solid mechanics](docs/packages/simcase/studio_3d.md#solid-mechanics-thermal-stress).

## 한국어

- `simcase` Studio: **엔진 경계 아래 3D 열응력 실행의 절대 상한.** 9.5 µm의 카드 1과 경계를 정한 조밀한 정육면체(meshloom·extrude 경로)를 Studio가 돌리는 그대로와 반복을 끈 채로 `POST /api/model3d/run`에 보내면 최대 메모리 4,096 MiB 이하, 1,800초 안에 끝나야 합니다(재기 전에 등록; 여섯 모두 지킴, 가장 큰 값 3,958.1 MiB). main 전용 job `studio-stress3d-caps`가 main push마다 확인합니다.

  [3D 보기, 고체 역학](packages/simcase/studio_3d.md#고체-역학열응력).
