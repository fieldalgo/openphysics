# Added

## English

- Studio: **The 3D frames page runs large-displacement frames.** A `mechanics.frame_large_displacement3d` document opens and runs on the page, and Lee's frame is among its examples. While the path runs, the page shows each state and its λ. A slider then runs over the states, showing each state's own number, its λ, and its stability from the negative-eigenvalue count ("not determined", never "stable", when the count is not known). It also shows the signed σ at the place of the largest |σ|. The load–displacement curve marks the unstable stretches and the critical points. Each galerkin part's end forces are given in its own axes, and parts are drawn straight. A path that stops is shown with its states so far and never called complete. Studio runs a path for up to 60 s with an estimate fitted post hoc; under arc length it stops the path at 60 s and keeps the states. [Workspace: 3D frames](docs/packages/simcase/workspace.md#3d-frames).

## 한국어

- Studio: **3D 골조 화면이 대변위 골조를 실행합니다.** `mechanics.frame_large_displacement3d` 문서를 화면에서 열고 실행하며, 예제에 Lee 골조가 있습니다. 경로를 푸는 동안 화면은 상태마다 그 λ를 보입니다. 그 뒤 슬라이더가 상태를 따라 움직이며 상태 번호, λ, 음의 고유값 수로 정한 안정성을 보입니다(수를 모르면 "안정"이 아니라 "정해지지 않음"). |σ|가 가장 큰 곳의 부호 있는 σ도 보입니다. 하중-변위 곡선은 불안정한 구간과 임계점을 표시합니다. 각 galerkin 조각의 끝단력은 그 조각의 축으로 주고, 조각은 곧게 그립니다. 멈춘 경로는 그때까지의 상태와 함께 보이고 끝까지 풀렸다고 하지 않습니다. Studio는 사후에 맞춘 어림으로 경로를 60초까지 실행하며, 호장법에서는 60초에 경로를 멈추고 상태를 남깁니다. [작업 공간: 3D 골조](packages/simcase/workspace.md#3d-골조).
