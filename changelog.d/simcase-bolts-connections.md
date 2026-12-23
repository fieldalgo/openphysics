# Added

## English

- simcase: **bolts, joints, links and springs in 3D documents** — `mechanics.elasticity3d` takes `bolts` (tighten to a force, lock, load), `joints` (the force between two parts and the warning `W-JOINT-OPENS` where any point of their common face is in tension, which tells tightening from the loads and also watches clamped faces that no joint names) and `connections` (rigid and distributing links with forces, moments and held components, springs between them or to ground). `mechanics.modes3d` takes `connections` with `point_masses`. There is no contact: joined parts stay joined. Examples: `bolted_plates.json`, `motor_bracket_modes.json`. [Bolts, joints, links and springs](docs/packages/simcase/mechanics_connections3d.md).
- physmat: `moment`, `axial_force`, `adjustment`, `mass` and `rotational_inertia` can be given in documents; diagnostic codes `W-JOINT-OPENS`, `W-BOLT-PUSHES` (a bolt pushes, which a real one cannot) and `I-JOINT-UNCHECKED`.

## 한국어

- simcase: **3D 문서의 볼트, 이음, 링크, 스프링** — `mechanics.elasticity3d`가 `bolts`(힘으로 조이고 잠근 뒤 하중을 줌), `joints`(두 부품 사이의 힘, 그리고 맞닿은 면의 어느 한 점이라도 인장이면 나는 경고 `W-JOINT-OPENS`. 조임 때문인지 하중 때문인지 가르고, 이름을 대지 않은 조임 면도 살핌), `connections`(힘·모멘트·붙든 성분이 있는 강체·분배 링크, 링크 사이나 `ground`에 이은 스프링)를 받습니다. `mechanics.modes3d`는 `point_masses`가 있는 `connections`를 받습니다. 접촉은 없어서 이어진 부품은 붙은 채로 있습니다. 예제: `bolted_plates.json`, `motor_bracket_modes.json`. [볼트, 이음, 링크, 스프링](packages/simcase/mechanics_connections3d.md).
- physmat: 문서에서 `moment`, `axial_force`, `adjustment`, `mass`, `rotational_inertia`를 줄 수 있습니다. 진단 코드 `W-JOINT-OPENS`, `W-BOLT-PUSHES`(실제 볼트와 달리 볼트가 미는 상태), `I-JOINT-UNCHECKED`가 늘었습니다.
