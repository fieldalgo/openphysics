# Changed

## English

- `galerkin`: **a heat solve with a source or a flux of one sign judges the bound that holds, instead of saying it "may overshoot".** Where heat is only added no temperature may fall below the coldest given one, where it is only removed none may rise above the hottest; that side is judged on the solved field, and the warning speaks only for an excursion above 1e-4 of the range (the record keeps every one above its tolerance). Where heat is both added and removed the note stays in the record. The text says first what happened (side, temperature, node), then the causes and the advice; the heat warning names the surface temperature as well as the heat. [Strong convection on coarse meshes](docs/packages/galerkin/thermal_flux_robin.md).

## 한국어

- `galerkin`: **한쪽 부호의 열원이나 열유속이 있는 열 풀이가 "넘칠 수 있다"고 말하는 대신 성립하는 범위를 판정합니다.** 열이 더해지기만 하면 주어진 가장 낮은 온도보다 낮은 온도가, 빠지기만 하면 가장 높은 온도보다 높은 온도가 있어서는 안 됩니다. 그쪽을 풀이한 온도로 판정하고, 경고는 범위의 1e-4를 넘는 벗어남에만 냅니다(기록은 허용 차를 넘는 모든 벗어남을 남김). 열이 더해지기도 하고 빠지기도 하면 그 메모는 기록에만 남습니다. 문구는 먼저 일어난 일(쪽, 온도, 절점), 다음에 원인과 권고를 말하고, 열 경고는 열과 함께 표면 온도도 말합니다. [거친 망에서의 강한 대류](packages/galerkin/thermal_flux_robin.md).
