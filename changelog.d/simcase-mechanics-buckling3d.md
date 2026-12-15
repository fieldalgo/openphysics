# Added

## English

- `simcase`: **`mechanics.buckling3d`, the linear buckling of a supported 3d component.** A third type of the kind `mechanics3d` gives the lowest positive load factors and mode shapes of one `3d` component under the prestress of its loads, through `galerkin.buckling3d.solve_linear_buckling_3d`: the geometry, mesh routes, supports and loads (traction, gauge pressure, body force) of `mechanics.elasticity3d`, 1 to 100 modes, the 100,000-unknown bound of `mechanics.modes3d`. A run equals the direct engine call bit for bit; a document without a load, the heat keys (no thermal prestress yet), a column in tension (no positive load factor) and the other refusals of the 3D mechanics types are refused at their paths. `simcase.solve_buckling3d`, `buckling3d_supports` and `check_buckling3d` work on an existing mesh. Linear tetrahedra lock in bending: on the example column the first load factor is 72.8, 19.4 and 4.85 % above Euler at 10, 5 and 2.5 mm. Example `examples/simcase/buckling_column.json`. [3D linear buckling](docs/packages/simcase/mechanics_buckling3d.md).

## 한국어

- `simcase`: **`mechanics.buckling3d`, 지지된 3d 구성 요소의 선형 좌굴.** 종류 `mechanics3d`의 세 번째 형식으로, `3d` 구성 요소 하나가 자기 하중의 예응력 아래에서 갖는 가장 낮은 양의 하중 배수와 모드 형상을 `galerkin.buckling3d.solve_linear_buckling_3d`로 구합니다. 형상·메시 경로·지지·하중(견인력·게이지 압력·체적력)은 `mechanics.elasticity3d`와 같고, 모드 1–100개, 크기 상한은 `mechanics.modes3d`의 미지수 100,000개입니다. 실행은 엔진 직접 호출과 비트까지 같습니다. 하중 없는 문서, 열 키(열 예응력은 아직 없음), 인장 기둥(양의 하중 배수 없음)과 3D 역학 형식의 다른 거부는 그 경로에서 거부합니다. `simcase.solve_buckling3d`, `buckling3d_supports`, `check_buckling3d`는 기존 메시에서 동작합니다. 선형 사면체는 굽힘에서 잠깁니다: 예제 기둥의 첫 하중 배수는 10, 5, 2.5 mm에서 Euler보다 72.8, 19.4, 4.85 % 큽니다. 예제 `examples/simcase/buckling_column.json`. [3D 선형 좌굴](packages/simcase/mechanics_buckling3d.md).
