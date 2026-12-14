# Added

## English

- `simcase.studio`: **temperature tables and coupled thermo-elasticity in thermo-structural runs of a version 14 CAD document.** A `thermo_structural` study evaluates a `young_modulus` table at each tetrahedron's mean temperature and takes the exact integral of a `thermal_expansion` table from `reference_kelvin` as the thermal strain. Its record is `cad-structural-v3`, with `thermal_strain_min` and `thermal_strain_max`, and it holds the `coupling` history when its heat study is a coupled Joule run. With `coupling.thermoelastic` over a transient heat study, each interval runs the staggered loop of `solve_transient_thermoelastic3d_coupled`: with the electric solve first under a coupled Joule heat study, then heat with the thermoelastic heat, then structure at the relaxed temperature. The heat ledger gives each body's `thermoelastic_w` per interval and uses the capacity at constant strain. The record keeps the displacement and stress maps at every saved time, followed by `saved_s`. Refusals:
  - before meshing, `CAD_MATERIAL_RANGE` `no_temperature` for a structural study with a modulus table;
  - before meshing, `CAD_MATERIAL_RANGE` `range` for a reference temperature outside the expansion table;
  - before meshing, `CAD_MATERIAL_PROPERTY` `capacity` for a material without tables whose capacity at constant strain is not positive;
  - during the solve, `CAD_MATERIAL_RANGE`, `CAD_MATERIAL_PROPERTY` `capacity` and `CAD_COUPLING`.

  A study without a table, and thermo-elastic coupling over a steady heat solve, give the version 13 record.

## 한국어

- `simcase.studio`: **버전 14 CAD 문서의 열-구조 실행에서 온도표와 연성 열탄성.** `thermo_structural` 스터디는 `young_modulus` 표를 사면체마다 평균 온도에서 평가하고, `thermal_expansion` 표를 `reference_kelvin`부터 정확히 적분한 값을 열변형률로 씁니다. 기록은 `cad-structural-v3`이며 `thermal_strain_min`과 `thermal_strain_max`를 담고, 열 스터디가 연성 Joule 실행이면 `coupling` 이력도 담습니다. 과도 열 스터디 위에서 `coupling.thermoelastic`을 켜면 구간마다 `solve_transient_thermoelastic3d_coupled`의 엇갈린 반복을 돕니다. 연성 Joule 열 스터디에서는 전기 풀이를 먼저 하고, 열탄성 열을 넣은 열 풀이와 감쇠한 온도에서의 구조 풀이가 뒤따릅니다. 열 장부에는 물체마다 구간별 `thermoelastic_w`가 들어가고 일정 변형률 열용량을 씁니다. 기록은 저장한 모든 시각의 변위와 응력 맵을 담고 그 뒤에 `saved_s`가 옵니다. 거부:
  - 메시 전, 계수 표가 있는 구조 스터디는 `CAD_MATERIAL_RANGE` `no_temperature`;
  - 메시 전, 팽창 표 밖의 기준 온도는 `CAD_MATERIAL_RANGE` `range`;
  - 메시 전, 표가 없는 재료의 일정 변형률 열용량이 양수가 아니면 `CAD_MATERIAL_PROPERTY` `capacity`;
  - 풀이 중에는 `CAD_MATERIAL_RANGE`, `CAD_MATERIAL_PROPERTY` `capacity`, `CAD_COUPLING`.

  표가 없는 스터디와, 정상 열 풀이 위의 열탄성 연성은 버전 13과 같은 기록을 냅니다.
