# Added

## English

- `galerkin.frame3d`: **`solve_frame_buckling_3d(..., torsional_buckling=False)`** leaves the axial-force torsion term out of the geometric stiffness, so the buckling factors are those of bending alone. Under a uniform axial force the pure torsional factor G J A/(Ip |N|) is repeated once per free twist unknown. On thin-walled open sections, whose torsional load is the lower one, it can therefore fill the first modes and hide the bending load. The docs say how to find the bending load with the default too: ask for more modes and read `torsion_energy_fraction`. [3D frames](docs/packages/galerkin/frame3d.md#model).

## 한국어

- `galerkin.frame3d`: **`solve_frame_buckling_3d(..., torsional_buckling=False)`**는 기하 강성에서 축력 비틀림 항을 빼므로, 좌굴 계수가 굽힘만의 계수가 됩니다. 균일 축력에서 순수 비틀림 계수 G J A/(Ip |N|)는 자유 비틀림 미지수마다 하나씩 중복됩니다. 그래서 비틀림 하중이 더 낮은 얇은 벽 열린 단면에서는 이 계수가 처음 모드들을 채워 굽힘 하중을 가릴 수 있습니다. 문서에는 기본값으로도 굽힘 하중을 찾는 법을 적었습니다: 모드를 더 요청하고 `torsion_energy_fraction`을 읽습니다. [3D 골조](packages/galerkin/frame3d.md#모델).
