# Fixed

## English

- `galerkin`: **a flux no longer hides every excursion of a transient conjugate heat run.** Any nonzero flux turned `ExcursionWarning` off, so 1 W/m² into a floor silenced a 4.3 K undershoot. A flux that heats now excuses only the side above the data, one that cools the side below; `excursion_above_data` and `excursion_below_data` give the two sides and the warning names the side it judges. [2D transient conjugate heat transfer](docs/packages/galerkin/transient_conjugate_heat.md).

## 한국어

- `galerkin`: **열유속이 과도 공액 열전달 실행의 모든 벗어남을 가리지 않습니다.** 0이 아닌 열유속이 하나라도 있으면 `ExcursionWarning`을 꺼서, 바닥으로 1 W/m²만 넣어도 4.3 K 아래로의 벗어남이 조용했습니다. 이제 데우는 열유속은 자료 위쪽만, 식히는 열유속은 아래쪽만 면제합니다. `excursion_above_data`와 `excursion_below_data`가 두 쪽을 주고, 경고는 판정한 쪽을 적습니다. [2D 과도 공액 열전달](packages/galerkin/transient_conjugate_heat.md).
