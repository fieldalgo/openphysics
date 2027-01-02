# Added

## English

- `simcase`: a multiphysics sweep takes one constant of a material, such as `materials.copper.thermal_conductivity`, and the values of a convection or a radiation at a face, such as `physics.heat.convection.top.heat_transfer_coefficient`. Each point is the document with that value written by hand, bit for bit, and only the physics that the value reaches are solved again. `sweep_point`, `optimize`, `uncertainty` and `fit` take the values of a convection and a radiation too, and the three drivers take one component of a vector as a variable, such as `physics.solid.traction.right[0]`. `optimize` and `uncertainty` still take only values with a unit, so no `emissivity`. Tables and models of a material, geometry and mesh values stay refused. See [sweeps](docs/packages/simcase/multiphysics_document.md#sweeps-one-value-several-points) and [one point of a sweep](docs/packages/simcase/sweep_point.md).

## 한국어

- `simcase`: 다중물리 sweep이 재료의 상수 하나(`materials.copper.thermal_conductivity` 등)와 한 면의 대류나 복사의 값(`physics.heat.convection.top.heat_transfer_coefficient` 등)을 받습니다. 각 지점은 그 값을 손으로 적은 문서와 비트까지 같고, 값이 닿는 물리만 다시 풉니다. 대류와 복사의 값은 `sweep_point`, `optimize`, `uncertainty`, `fit`도 받고, 뒤의 세 기능은 벡터의 한 성분(`physics.solid.traction.right[0]` 등)을 변수로 받습니다. `optimize`와 `uncertainty`는 전처럼 단위가 있는 값만 받으므로 `emissivity`는 받지 않습니다. 재료의 표와 모델, 형상과 메시의 값은 그대로 거부합니다. [sweep](packages/simcase/multiphysics_document.md#sweep-값-하나-여러-지점)과 [스윕의 한 점](packages/simcase/sweep_point.md)을 보십시오.
