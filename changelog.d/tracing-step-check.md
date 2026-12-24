# Added

## English

- `galerkin`, `simcase`: **tracing can check its own steps (`check_steps`).** Particles and rays took a wrong path without a word when the steps were too long: a charge in a trap with 8 steps a period was 89 % off, a particle in a shaken flow with one step a period 139 times too far. `check_steps=True`, in documents `"check_steps": true`, traces once more with half the step, gives `half_step_change` and warns. It is off by default because it triples the cost; the summary says when nothing was checked. [Limitations](docs/packages/galerkin/particle_tracing.md#limitations).
- `galerkin`, `simcase`: **rays say when the mesh misleads them.** A warning names the plane normals of a curved surface (`"facet"`, still the default) and an index given at the vertices whose gradient varies too much within a tetrahedron. The paths are unchanged. The docs now say that drag has no slip correction for particles below a few micrometres in air, and the settling-beads example accepts its added-mass warning with the reason. [Limitations](docs/packages/galerkin/ray_tracing.md#limitations).

## 한국어

- `galerkin`, `simcase`: **추적이 자기 단계를 확인할 수 있습니다(`check_steps`).** 단계가 너무 길면 입자와 광선이 말없이 틀린 길을 갔습니다. 가둠 전기장 속 전하는 한 주기에 8단계일 때 89 % 어긋났고, 흔들리는 유동의 입자는 한 주기에 한 단계일 때 139배 멀리 갔습니다. `check_steps=True`(문서에서는 `"check_steps": true`)는 단계를 반으로 줄여 한 번 더 추적하고 `half_step_change`를 주며, 크면 경고합니다. 비용이 세 배라 기본값은 끔이고, 확인하지 않았으면 요약에 그렇게 적습니다. [한계](packages/galerkin/particle_tracing.md#한계).
- `galerkin`, `simcase`: **메시 때문에 광선이 틀릴 수 있을 때 알립니다.** 굽은 면에서 삼각형의 법선을 쓴 경우(`"facet"`, 여전히 기본값)와, 꼭짓점 값으로 준 굴절률의 기울기가 사면체 안에서 너무 많이 변하는 경우입니다. 경로는 바뀌지 않습니다. 공기 속 몇 µm보다 작은 입자의 항력에 미끄럼 보정이 없다는 것도 문서에 적었고, 가라앉는 유리구 예제는 부가 질량 경고를 이유와 함께 받아들입니다. [한계](packages/galerkin/ray_tracing.md#한계).
