# Added

## English

- A `mechanics.homogenization3d` document whose materials give `linear_expansion_coefficient` and `thermal_conductivity` also gives their effective values, and `simcase material` puts them in its entry, which `mechanics.thermoelastic3d` takes as it is. A conductivity that couples the axes of the cell by more than 1 % is left out, with the reason. [Use the result as a material](docs/packages/simcase/homogenization.md#use-the-result-as-a-material).
- `galerkin.homogenization.homogenize_elasticity_and_expansion`: the results of `homogenize_elasticity` and `homogenize_thermal_expansion` from one factorization, bit for bit. [Periodic unit cells](docs/packages/galerkin/homogenization.md).

## 한국어

- 재료가 `linear_expansion_coefficient`와 `thermal_conductivity`를 준 `mechanics.homogenization3d` 문서는 그 유효값도 냅니다. `simcase material`은 이것을 항목에 넣어 `mechanics.thermoelastic3d`가 그대로 받습니다. 셀의 축 사이 결합이 1 %를 넘는 열전도도는 이유를 적고 뺍니다. [결과를 재료로 쓰기](packages/simcase/homogenization.md#결과를-재료로-쓰기).
- `galerkin.homogenization.homogenize_elasticity_and_expansion`: `homogenize_elasticity`와 `homogenize_thermal_expansion`의 결과를 한 번의 분해로 비트까지 같게 함께 줍니다. [주기 단위 셀](packages/galerkin/homogenization.md).
