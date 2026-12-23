# Changed

## English

- `galerkin`: **3D J2 plasticity factors an elastic increment's starting tangent once.** While the body stays elastic, the tangent at the start of each load increment is bitwise that of the previous increment, and it was factored again every time. The factor is now kept and reused for a bitwise-identical tangent. It is released before any Newton-iteration factor, so one factor is alive at a time, as before. Every result is bit for bit the same. [3D plasticity](docs/packages/galerkin/plasticity3d.md#limits).

## 한국어

- `galerkin`: **3D J2 소성이 탄성 증분의 시작 접선을 한 번만 분해합니다.** 물체가 탄성인 동안 하중 증분마다 시작 접선이 앞 증분의 것과 비트까지 같은데도 매번 다시 분해했습니다. 이제 그 분해를 남겨 두고 비트까지 같은 접선에 다시 씁니다. Newton 반복의 분해 전에 놓으므로 살아 있는 분해는 전처럼 하나입니다. 모든 결과가 비트까지 같습니다. [3D 소성](packages/galerkin/plasticity3d.md#한계).
