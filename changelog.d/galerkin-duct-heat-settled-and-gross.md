# Fixed

## English

- `galerkin`: `solve_duct_heat_entry` gives no Nusselt number (NaN) where the liquid has reached the temperature of its walls to 1e-11; it was a number made of rounding. The heat balances of `galerkin.duct_heat` and the `own_heat_share` of `galerkin.duct_buoyancy` count the heat wall by wall, so one wall heated and another cooled no longer divides by nearly nothing.

## 한국어

- `galerkin`: `solve_duct_heat_entry`는 액체가 벽 온도에 1e-11까지 이른 곳에서 Nusselt 수를 주지 않습니다(NaN). 전에는 반올림으로 만들어진 수가 나왔습니다. `galerkin.duct_heat`의 열 균형과 `galerkin.duct_buoyancy`의 `own_heat_share`는 열을 벽마다 따로 셈하므로, 한쪽을 가열하고 다른 쪽을 식혀도 거의 0으로 나누지 않습니다.
