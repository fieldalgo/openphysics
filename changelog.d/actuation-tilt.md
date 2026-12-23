# Fixed

## English

- `galerkin`, `simcase`: **the usable limit of 2D electrostatic actuation includes tilting.** For a plate on a thin post the stability limit had been up to 1.9 times too high, on the unsafe side: the tilt was taken for an error of the mesh. A model cut at planes of symmetry cannot tilt at all, and its results now say so (`symmetry_note`). A mesh too coarse to tell a tilt from its own error is named, with the voltage, unless an overhang has a single element along it: there a tilt can still be missed without a warning. [Electrostatic actuation](docs/packages/galerkin/electrostatic_actuation.md#motions-of-the-body).

## 한국어

- `galerkin`, `simcase`: **2D 정전 구동의 쓸 수 있는 한계가 기움까지 셉니다.** 가는 기둥에 매단 판에서 안정 한계가 최대 1.9배 높게, 곧 위험한 쪽으로 나왔습니다. 기움을 메시의 오차로 여겼기 때문입니다. 대칭면에서 자른 모형은 아예 기울 수 없으며, 이제 결과가 그렇게 적습니다(`symmetry_note`). 메시가 거칠어 기움인지 메시의 오차인지 가릴 수 없으면 그 전압과 함께 알립니다. 다만 내민 쪽에 요소가 하나뿐이면 기움을 경고 없이 놓칠 수 있습니다. [정전 구동](packages/galerkin/electrostatic_actuation.md#몸-전체의-움직임).
