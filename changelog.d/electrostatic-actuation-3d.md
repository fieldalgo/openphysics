# Added

## English

- `galerkin`: **electrostatic actuation and pull-in in 3D** (`galerkin.electrostatic_actuation3d`), for stiff structures whose field at the sides matters, such as narrow beams, with an optional uniform initial stress. It gives the voltage–displacement curve, the usable limit, the states at given voltages and the natural frequencies there. Surface ripples are not judged: solids soft enough for them are refused with an error. A model cut at planes of symmetry judges only motions with that symmetry, and its result says so. [Electrostatic actuation in 3D](docs/packages/galerkin/electrostatic_actuation3d.md).

## 한국어

- `galerkin`: **3D 정전 구동과 풀인**(`galerkin.electrostatic_actuation3d`). 좁은 보처럼 옆면의 전기장이 중요한 단단한 구조를 풀며, 균일한 초기응력을 줄 수 있습니다. 전압–변위 곡선, 쓸 수 있는 한계, 주어진 전압의 상태와 그 고유진동수를 냅니다. 표면 잔물결은 판정하지 않고, 잔물결이 생길 만큼 무른 고체는 오류로 거부합니다. 대칭면에서 자른 모형은 그 대칭을 가진 움직임만 판정하며, 결과가 그렇게 적습니다. [3D 정전 구동](packages/galerkin/electrostatic_actuation3d.md).
