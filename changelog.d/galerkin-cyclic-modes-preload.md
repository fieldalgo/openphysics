# Added

## English

- `galerkin`: **natural frequencies of a spinning, heated or loaded wheel from one sector.** `solve_cyclic_modes_3d` takes `angular_velocity`, `traction`, `body_force_density` and `temperature`, and gives the frequencies per harmonic index with stress stiffening and spin softening, equal to those of the whole wheel to 1e-12. The Coriolis force is not in them: the result tells how much it would change each one, and warns above 1 %. Loads that have buckled the wheel are refused. Without a preload the results are unchanged to the bit. [Vibration under a preload](docs/packages/galerkin/cyclic_symmetry3d.md#vibration-under-a-preload).

## 한국어

- `galerkin`: **돌거나 뜨겁거나 하중을 받는 바퀴의 고유진동수를 한 조각으로 구합니다.** `solve_cyclic_modes_3d`가 `angular_velocity`, `traction`, `body_force_density`, `temperature`를 받아 응력 강성화와 회전 연화가 든 진동수를 조화 지수별로 주며, 바퀴 전체의 값과 1e-12까지 같습니다. 코리올리 힘은 들어 있지 않습니다. 결과가 각 진동수를 얼마나 바꿀지 알리고 1 %를 넘으면 경고합니다. 바퀴를 좌굴시킨 하중은 거부합니다. 하중이 없으면 결과는 비트까지 그대로입니다. [미리 걸린 하중 아래의 진동](packages/galerkin/cyclic_symmetry3d.md#미리-걸린-하중-아래의-진동).
