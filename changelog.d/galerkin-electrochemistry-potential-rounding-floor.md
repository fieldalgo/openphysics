# Changed

## English

- `galerkin.electrochemistry`: the scale of the two current rows (electrolyte and solid potential) is at least the rounding floor of the same terms at the absolute level (the shared `_rounding_floor` rule), so that a potential held only to eps |φ| no longer stops the solve just above its acceptance. With both porous electrodes set by currents and a solid near 1 or 3.9 V, the solve stopped at 2e-10 and 3.7e-10 ("line search found no decrease"), where the floor of those rows is 8.4e-10 and 3e-9; it now converges. No case that converged before changes.

## 한국어

- `galerkin.electrochemistry`: 두 전류 행(전해질과 고체 전위)의 크기가 같은 항의 절대 수준 반올림 바닥(공유 `_rounding_floor` 규칙)보다 작지 않으므로, eps |φ|까지만 담기는 전위가 더는 받아들임 바로 위에서 풀이를 멈추지 않습니다. 두 다공성 전극을 모두 전류로 정하고 고체가 1 V나 3.9 V 근처이면 풀이가 2e-10과 3.7e-10에서 멈췄는데("line search found no decrease"), 그 행들의 바닥은 8.4e-10과 3e-9입니다. 이제 수렴합니다. 전에 수렴하던 사례는 바뀌지 않습니다.
