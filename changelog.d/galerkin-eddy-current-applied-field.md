# Added

## English

- `galerkin`: **a uniform applied magnetic field for the 2D and axisymmetric time-harmonic eddy-current solvers.** `solve_eddy_current` takes `applied_magnetic_flux_density=(B_x, B_y)` and `solve_axisymmetric_eddy_current` takes `(0, B_z)`, real or complex, together with conductor or coil currents. The flux walls then carry the applied field's potential as the far boundary; walls that touch a conductor or magnetic material and natural edges that are not normal to the field are refused. Results without the argument are byte-identical. Checked against closed forms of a cylinder, a lamination, a sphere, a spherical shell and an axial cylinder, and against scikit-fem. [Eddy currents](docs/packages/galerkin/eddy_current.md#uniform-applied-field), [axisymmetric](docs/packages/galerkin/eddy_current_axisymmetric.md#uniform-applied-field).

## 한국어

- `galerkin`: **2D·축대칭 시간 조화 와전류 풀이의 균일 외부 자기장.** `solve_eddy_current`가 `applied_magnetic_flux_density=(B_x, B_y)`를, `solve_axisymmetric_eddy_current`가 `(0, B_z)`를 받습니다. 실수나 복소수이며 도체나 코일 전류와 함께 줄 수 있습니다. 이때 자속 벽은 먼 경계로서 외부장의 퍼텐셜을 갖고, 도체나 자성체에 닿는 벽과 외부장에 수직이 아닌 자연 경계는 거부합니다. 인자를 주지 않은 결과는 바이트까지 같습니다. 원통, 적층판, 구, 구 껍질, 축방향 원통의 닫힌 꼴과 scikit-fem으로 확인했습니다. [와전류](packages/galerkin/eddy_current.md), [축대칭](packages/galerkin/eddy_current_axisymmetric.md).
