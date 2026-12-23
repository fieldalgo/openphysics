# Changed

## English

- `galerkin`: **the buoyant flow engines' resolution warning no longer states its number as a bound.** "rounding limits the resolution" said the velocity was wrong by about eps T0 / dT (or 10 x eps T0 / dT after a Newton stop above the rows' rounding). Both numbers were measured on a side-heated air square only; with heat entering through a wall flux or a volume source the steady error was 2 to 12 times larger (water heated by a wall flux, Ra 1e6, 1e-8 K: 2.6e-4 against 2.2e-5 stated). The warning, the physmat registry entry `W-ROUNDING-RESOLUTION` and the pages now say "at least about" and name the case. [Buoyant flow in 2D](docs/packages/galerkin/buoyant_flow.md).

## 한국어

- `galerkin`: **부력 유동 엔진의 분해능 경고가 그 수를 더는 상한처럼 밝히지 않습니다.** "rounding limits the resolution"은 속도가 대략 eps T0 / dT만큼(행의 반올림 위에서 Newton이 멈춘 뒤에는 10 x eps T0 / dT만큼) 틀린다고 했습니다. 두 수는 옆에서 데운 공기 정사각형에서만 잰 것이었고, 벽 열유속이나 체적 열원으로 열이 들어오면 정상 오차가 2~12배 컸습니다(벽 열유속으로 데운 물, Ra 1e6, 1e-8 K: 밝힌 2.2e-5에 대해 2.6e-4). 경고, physmat 등록 항목 `W-ROUNDING-RESOLUTION`, 문서가 이제 "적어도 대략"이라고 쓰고 그 경우를 밝힙니다. [2D 부력 유동](packages/galerkin/buoyant_flow.md).
