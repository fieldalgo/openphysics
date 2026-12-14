# Added

## English

- `simcase`: **temperature tables and the coupled Joule solve on tetrahedra.** `TemperatureTable` holds a property at increasing temperatures, linear between them, with the exact integral that gives a thermal strain. A temperature outside the table raises `TableRangeError`; nothing is extrapolated. `solve_joule3d_coupled` (steady) and `solve_transient_joule3d_coupled` (one loop per interval) iterate the electric solve with σ(T) and the heat solve heated by its Joule power. They stop when the largest undamped temperature update is within the tolerance and σ changes by at most 10⁻⁸, and raise `CouplingError` with the last changes otherwise. `solve_electric3d` takes `element_conductivity`, a conductivity per tetrahedron.

## 한국어

- `simcase`: **온도표와 사면체 위의 연성 Joule 풀이.** `TemperatureTable`은 오름차순 온도에서 주어진 물성값을 담고, 그 사이는 선형이며, 열변형률을 주는 정확한 적분을 함께 제공합니다. 표 밖의 온도는 `TableRangeError`를 내고 외삽하지 않습니다. `solve_joule3d_coupled`(정상)와 `solve_transient_joule3d_coupled`(구간마다 한 번의 반복)는 σ(T)로 전기 문제를 풀고, 그 Joule 열로 데운 열 문제를 풀기를 되풀이합니다. 가장 큰 감쇠 전 온도 변화가 허용치 안이고 σ 변화가 10⁻⁸ 이하이면 멈추고, 그렇지 않으면 마지막 변화량과 함께 `CouplingError`를 냅니다. `solve_electric3d`는 사면체별 전도도 `element_conductivity`를 받습니다.
