# Changed

## English

- `simcase`: **`flow.mhd2d` says when the magnetic field does not brake the flow, and gives the pressure drop.** `I-MHD-FIELD-IDLE` names a field normal to the plane that closes no electric circuit, also between conducting walls or with one grounded wall: the flow is then the one without a field. `I-MHD-FIELD-ALONG-FLOW` names a flow along the field, whose Hartmann number uses a length along the channel; the length is now printed and in the summary as `hartmann_length`. `mean_pressure` per flow boundary and `pressure_drop` are new, and `mesh_dependent_mean_pressure` names an inlet beside a wall, where they have no limit under refinement. The summary before the solve lists the boundaries that are open because no velocity or traction names them. No solved number changed. [Liquid metal flow](docs/packages/simcase/mhd2d.md).

## 한국어

- `simcase`: **`flow.mhd2d`가 자기장이 흐름을 늦추지 않는 경우를 알리고 압력강하를 줍니다.** `I-MHD-FIELD-IDLE`은 면에 수직인 자기장이 전기 회로를 닫지 못하는 경우를 알립니다. 도체 벽 사이나 벽 하나만 접지했을 때도 그렇고, 이때 유동은 자기장이 없을 때와 같습니다. `I-MHD-FIELD-ALONG-FLOW`는 흐름이 자기장과 나란해 Hartmann 수가 채널 방향 길이를 쓰는 경우를 알립니다. 그 길이는 이제 로그와 요약의 `hartmann_length`에 나옵니다. 유동 경계마다의 `mean_pressure`와 `pressure_drop`이 새로 생겼고, `mesh_dependent_mean_pressure`는 격자를 줄여도 이 값이 수렴하지 않는 벽 옆의 입구를 알립니다. 풀기 전의 요약은 속도도 트랙션도 없어 열려 있는 경계를 적습니다. 푼 값은 바뀌지 않았습니다. [액체금속 유동](packages/simcase/mhd2d.md).
