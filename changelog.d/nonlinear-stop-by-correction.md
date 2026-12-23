# Fixed

## English

- `galerkin`, `simcase`: **plastic and hyperelastic solids no longer refuse slender bodies whose answer is right.** On ten-node tetrahedra the residual of a bar 200 times as long as thick stalls at the rounding of its displacements, above the tolerance. Such a step is now accepted by the Newton correction left, which `stopping_correction_history` keeps as an estimate of the error. Solves that met the tolerance are unchanged to the bit. [Residuals that stall at rounding](docs/packages/galerkin/plasticity3d.md#residuals-that-stall-at-rounding).

## 한국어

- `galerkin`, `simcase`: **소성과 초탄성 풀이가 답이 맞는 가늘고 긴 물체를 거부하지 않습니다.** 길이가 두께의 200배인 10절점 막대에서는 잔차가 변위의 반올림에 막혀 허용값에 닿지 않습니다. 이제 그런 단계는 남은 Newton 보정으로 판단하고, 그 크기를 오차의 추정으로 `stopping_correction_history`에 남깁니다. 허용값을 만족하던 풀이는 비트까지 같습니다. [반올림에 막힌 잔차](packages/galerkin/plasticity3d.md#반올림에-막힌-잔차).
