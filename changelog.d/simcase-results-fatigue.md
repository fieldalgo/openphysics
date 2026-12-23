# Added

## English

- `simcase`: **`results.fatigue`.** A `mechanics.transient_thermoelastic3d` or `mechanics.transient3d` document can ask for the fatigue life of each tetrahedron from the stress history it stores: rainflow counting and Miner's sum over each material's Basquin curve, with the signed von Mises or the maximum principal stress and an optional Goodman, Gerber or Smith–Watson–Topper correction. `fields.npz` gains `miner_sum` and `repeats_to_failure`, equal to `galerkin.fatigue` bit for bit, and the summary the worst place and its cycles. Without the request a result is unchanged. Example `fatigue_power_cycle`. [Fatigue life](docs/packages/simcase/fatigue_life.md).

## 한국어

- `simcase`: **`results.fatigue`.** `mechanics.transient_thermoelastic3d`와 `mechanics.transient3d` 문서는 저장하는 응력 이력에서 사면체마다 피로 수명을 요청할 수 있습니다. 재료마다 Basquin 곡선에 rainflow 계수와 Miner 합을 쓰고, 부호 있는 von Mises 응력이나 최대 주응력, Goodman·Gerber·Smith–Watson–Topper 보정을 고릅니다. `fields.npz`에 `galerkin.fatigue`와 비트까지 같은 `miner_sum`과 `repeats_to_failure`가, 요약에 가장 나쁜 곳과 그 사이클이 더해집니다. 요청하지 않은 결과는 그대로입니다. 예제는 `fatigue_power_cycle`입니다. [피로 수명](packages/simcase/fatigue_life.md).
