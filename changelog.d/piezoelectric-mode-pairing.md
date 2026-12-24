# Fixed

## English

- `simcase`: **`piezoelectric.modes3d` pairs resonances and antiresonances by mode shape, not by order.** The radial mode of a disc passes other modes when the terminal opens, so the one useful mode got no coupling factor: a PZT-4 disc 10 mm wide and 2 mm thick now reports 225.7 and 263.5 kHz, `k_eff` 0.52. A mode without a partner says why and what to change. `antiresonant_frequency` lists the partner of each resonance. Runs whose order was right are unchanged. [Pairing](docs/packages/simcase/piezoelectric_modes3d.md#pairing).
- `simcase`: **`piezoelectric.modes3d` gives no coupling factor to a rigid motion.** A free body asked for six modes or fewer reported 0 Hz with `k_eff` up to 1.000, because the largest frequency it compared with was rounding too.

## 한국어

- `simcase`: **`piezoelectric.modes3d`가 공진과 반공진을 순서가 아니라 모드 모양으로 짝짓습니다.** 원판의 반지름 모드는 단자를 열면 다른 모드를 앞지르므로, 쓸모 있는 모드 하나만 결합계수가 없었습니다. 지름 10 mm, 두께 2 mm인 PZT-4 원판은 이제 225.7과 263.5 kHz, `k_eff` 0.52를 냅니다. 짝이 없는 모드는 까닭과 고칠 것을 말합니다. `antiresonant_frequency`는 공진마다의 짝입니다. 순서가 맞던 실행은 그대로입니다. [짝짓기](packages/simcase/piezoelectric_modes3d.md#짝짓기).
- `simcase`: **`piezoelectric.modes3d`가 강체 운동에 결합계수를 내지 않습니다.** 자유 물체에 모드를 여섯 개 이하로 청하면 0 Hz에 `k_eff`를 많게는 1.000으로 냈습니다. 견준 가장 큰 진동수도 반올림이었기 때문입니다.
