# Changed

## English

- `galerkin`, `simcase`: **3D steady electric conduction solves conductors that no terminal touches up to a conductivity ratio of about 1e12.** They were refused from about 2e5 on, by the power balance. A refused solution is corrected from the residual of its potential differences, with the factor or the preconditioner it has. Solutions that were accepted keep their bits. [Details](docs/packages/galerkin/electric_steady3d.md#conductors-that-no-terminal-touches).

## 한국어

- `galerkin`, `simcase`: **3D 정상 전기 전도가 단자가 닿지 않는 도체를 전도율 비 약 1e12까지 풉니다.** 전에는 비 2e5쯤부터 전력 균형이 거부했습니다. 거부된 해를 이미 있는 분해나 전처리로, 전위차에서 계산한 잔차에 대해 보정합니다. 받아들이던 해는 비트까지 그대로입니다. [자세히](packages/galerkin/electric_steady3d.md#단자가-닿지-않는-도체).
