# Fixed

## English

- `simcase optimize`: **a boundary name with dots is found in a variable's path and in a result's path.** `physics.j.prescribed_electric_potential.core.top` and `balance.inward_current.core.top` were refused with "names nothing in the model" and "is not in the run's summary.json", although `sweep_point` takes the same path. Such names are usual on 3D bodies. `simcase uncertainty` reads result paths the same way now. [Design optimization](docs/packages/simcase/optimization.md#the-spec).

## 한국어

- `simcase optimize`: **점이 든 경계 이름을 변수의 경로와 결과의 경로에서 찾습니다.** `physics.j.prescribed_electric_potential.core.top`과 `balance.inward_current.core.top`이 «names nothing in the model»과 «is not in the run's summary.json»으로 거부되었습니다. `sweep_point`는 같은 경로를 받습니다. 3D 물체에서는 이런 이름이 보통입니다. `simcase uncertainty`도 이제 결과 경로를 같은 방식으로 읽습니다. [설계 최적화](packages/simcase/optimization.md).
