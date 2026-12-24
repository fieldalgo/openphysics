# Fixed

## English

- `galerkin.fsi`: **the large-deformation solid solves at any size.** The floor of the static St. Venant–Kirchhoff Newton iteration was 1e-13 E times the area, a force instead of a force per depth. A lightly loaded cantilever of 1 mm or less was refused with `SolidConvergenceError`, and one of 1 km or more stopped early, up to 2.0e-6 off. The floor is now 16 eps times the size at which the internal forces round, the measure the dynamic solve already used. From 1 nm to 100 km the displacement over the size agrees within 6.5e-12. The FSI1 benchmark is unchanged to the digits documented (relative changes up to 1e-12). [Validation](docs/packages/galerkin/fsi.md#validation).

## 한국어

- `galerkin.fsi`: **대변형 고체가 어떤 크기에서도 풀립니다.** 정적 St. Venant–Kirchhoff Newton 반복의 바닥값이 1e-13 E 곱하기 면적이어서, 깊이당 힘이 아니라 힘의 단위였습니다. 하중이 작은 1 mm 이하 외팔보는 `SolidConvergenceError`로 거절됐고, 1 km 이상은 일찍 멈춰 최대 2.0e-6 어긋났습니다. 이제 바닥값은 내부 힘이 반올림되는 크기의 16 eps이며, 동적 풀이가 이미 쓰던 척도입니다. 1 nm–100 km에서 크기로 나눈 변위가 6.5e-12 안에서 같습니다. FSI1 벤치마크는 문서에 적힌 자릿수까지 그대로입니다(상대 변화 최대 1e-12). [검증](packages/galerkin/fsi.md#검증).
