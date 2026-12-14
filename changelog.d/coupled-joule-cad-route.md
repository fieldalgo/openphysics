# Added

## English

- `simcase.studio`: **coupled Joule runs of a version 14 CAD document.** A `joule` study whose conducting body gives its electrical conductivity as a table of temperatures runs the Picard loop of `solve_joule3d_coupled` (steady, from the mean of the fixed temperatures or 293.15 K) or `solve_transient_joule3d_coupled` (one loop per interval). It writes `cad-joule-v3`, with `values.coupling` after the heat part and, for a transient run, each conducting body's Joule heat per interval in the heat ledger. A temperature outside the table is refused with `CAD_MATERIAL_RANGE` `range`, a loop that does not converge with `CAD_COUPLING` `iterations`, and an `electric` study with a conductivity table before meshing with `CAD_MATERIAL_RANGE` `no_temperature`. A study without a table gives the version 13 record. The server's summary adds `coupling/iterations` and the structural `thermal_strain_min` and `thermal_strain_max`. Both solvers now also return the conductivity of their last electric solve.

## 한국어

- `simcase.studio`: **버전 14 CAD 문서의 연성 Joule 실행.** 도체 물체가 전기전도도를 온도표로 주는 `joule` 스터디는 `solve_joule3d_coupled`(정상, 고정 온도들의 평균 또는 293.15 K에서 시작)나 `solve_transient_joule3d_coupled`(구간마다 한 번의 반복)의 Picard 반복으로 풀립니다. 기록은 `cad-joule-v3`이며, 열 부분 뒤에 `values.coupling`이 오고, 과도 실행에서는 도체 물체마다 구간별 Joule 열이 열 장부에 들어갑니다. 표 밖의 온도는 `CAD_MATERIAL_RANGE` `range`로, 수렴하지 않는 반복은 `CAD_COUPLING` `iterations`로 거부합니다. 전도도 표가 있는 `electric` 스터디는 메시 전에 `CAD_MATERIAL_RANGE` `no_temperature`로 거부합니다. 표가 없는 스터디는 버전 13과 같은 기록을 냅니다. 서버 요약에는 `coupling/iterations`와 구조 해석의 `thermal_strain_min`, `thermal_strain_max`가 추가됩니다. 두 풀이기는 마지막 전기 풀이의 전도도도 함께 반환합니다.
