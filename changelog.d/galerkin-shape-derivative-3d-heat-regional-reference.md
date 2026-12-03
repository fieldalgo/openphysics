# Fixed

## English

- The `motion=` path of `galerkin.solve_steady_heat_3d` now solves its correction over the same equal-conductivity regional reference temperatures as the ordinary solve (a region without a prescribed temperature takes its mean temperature in the base solve). Its reactions, flux and their JAX derivative no longer lose digits in a highly conductive region: for two solids of k = 1 and 1e8 on the halves of a 1 m cube they were 1.4e-8, 4.9e-8 and 5.5e-7 of the series heat rate off, and are now within 2e-15. [Shape derivative, 3D steady heat](docs/packages/galerkin/shape_derivative.md#3d-steady-heat).

## 한국어

- `galerkin.solve_steady_heat_3d`의 `motion=` 경로가 일반 풀이와 같은 열전도율별 영역 기준 온도로 보정을 풉니다(고정 온도가 없는 영역은 기준 풀이에서의 평균 온도). 고전도 영역에서 반력, 열류와 그 JAX 미분이 더는 유효숫자를 잃지 않습니다. 1 m 정육면체의 두 반쪽이 k = 1과 1e8인 두 고체에서 직렬 열류와의 차이가 1.4e-8, 4.9e-8, 5.5e-7이었고, 이제 2e-15 이내입니다. [형상 미분, 3D 정상 열](packages/galerkin/shape_derivative.md#3d-정상-열).
