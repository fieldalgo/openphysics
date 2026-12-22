# Added

## English

- `galerkin`: **3D particle tracing in given fields.** `galerkin.particle_tracing.trace_charged_particles_3d` follows charges in electric and magnetic fields (Boris steps), and `trace_drag_particles_3d` small spheres in a flow with Stokes or Schiller–Naumann drag, gravity, buoyancy and an electric force. The fields are constants, callables or arrays on the mesh, such as the results of the 3D electrostatic, magnetostatic and Navier–Stokes solves; walls stop, reflect or release particles by face tag. All checks registered before the code were met, among them end points within 2.2e-5 of the path length of VTK's tracker (gate 1e-4). One-way only: no space charge, collisions, added mass or relativity. physmat's registry gains `particle_charge`, `particle_mass`, `particle_diameter` and `particle_density`. [Particle tracing](docs/packages/galerkin/particle_tracing.md).

## 한국어

- `galerkin`: **주어진 장 속 3D 입자 추적.** `galerkin.particle_tracing.trace_charged_particles_3d`는 전기장·자기장 속 전하를 Boris 단계로 따라가고, `trace_drag_particles_3d`는 유동 속 작은 구를 Stokes 또는 Schiller–Naumann 항력, 중력, 부력, 전기력과 함께 따라갑니다. 장은 상수, 함수 또는 메시 위 배열이며 3D 정전기·정자기·Navier–Stokes 풀이의 결과를 그대로 쓸 수 있습니다. 벽은 면 태그에 따라 입자를 멈추거나 반사하거나 내보냅니다. 코드보다 먼저 등록한 기준을 모두 충족했고, 끝점은 VTK 추적기와 경로 길이의 2.2e-5 안에서 일치합니다(기준 1e-4). 한 방향 결합만 지원하며 공간 전하, 충돌, 부가 질량, 상대론은 없습니다. physmat 등록부에 `particle_charge`, `particle_mass`, `particle_diameter`, `particle_density`가 생겼습니다. [입자 추적](packages/galerkin/particle_tracing.md).
