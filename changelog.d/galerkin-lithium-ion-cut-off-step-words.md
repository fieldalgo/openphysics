# Changed

## English

- `galerkin`: in `galerkin.lithium_ion`, a step that does not converge while `lower_voltage_cut_off` is given now says that the voltage probably crossed the cut-off inside that step, gives the last converged time and its voltage, and asks for shorter steps from that time; it no longer advises setting the cut-off that is already set. [Lithium-ion cell](docs/packages/galerkin/lithium_ion.md#formulation).

## 한국어

- `galerkin`: `galerkin.lithium_ion`에서 `lower_voltage_cut_off`가 주어졌는데 단계가 수렴하지 않으면, 이제 전압이 그 단계 안에서 차단 전압을 넘었을 가능성이 크다고 말하고, 마지막으로 수렴한 시각과 그 전압을 밝히며, 그 시각부터 더 짧은 단계를 요청합니다. 이미 주어진 차단 전압을 설정하라고 권하지 않습니다. [리튬 이온 전지](packages/galerkin/lithium_ion.md#정식화).
