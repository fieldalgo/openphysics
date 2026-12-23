# Fixed

## English

- `galerkin`: **`solve_transient_fsi_2d` explains a solid that slides along a prescribed fluid boundary.** When an interface node on a no-slip wall moves along it, the wall and the interface give the fluid two velocities at that node. The run used to stop with the flow solver's bare "two different values". It now raises a ValueError that names the time step, the boundary, the cause and the remedy: hold the solid where it meets that boundary. [2D FSI](docs/packages/galerkin/fsi.md#limits).

## 한국어

- `galerkin`: **지정된 유체 경계를 따라 미끄러지는 고체를 `solve_transient_fsi_2d`가 설명합니다.** no-slip 벽 위의 경계면 절점이 벽을 따라 움직이면, 벽과 경계면이 그 절점의 유체에 서로 다른 두 속도를 줍니다. 이전에는 유동 풀이기의 "two different values"라는 메시지만 남기고 멈췄습니다. 이제는 시간 걸음, 경계, 원인과 처방을 담은 ValueError를 냅니다. 처방은 고체가 그 경계와 만나는 곳을 고정하는 것입니다. [2D FSI](packages/galerkin/fsi.md#한계).
