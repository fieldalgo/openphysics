# Added

## English

- `galerkin`: `solve_two_phase_flow` warns (`AreaChangeWarning`) when the inside phase has lost or gained more than 1 % of its area by the end of the run, not counting what crossed the boundary, and names the two options that keep it, `area_correction=True` and `redistancing="interface_preserving"`. The default redistancing loses a little area in every step: a rising bubble at h = 1/20 loses 4.3 % in 0.5 s without a word. Results do not change. [Level sets and two-phase flow](docs/packages/galerkin/level_set.md#limits).

## 한국어

- `galerkin`: `solve_two_phase_flow`가 끝났을 때 안쪽 상이 경계로 드나든 양을 빼고도 면적의 1 %를 넘게 잃거나 얻었으면 `AreaChangeWarning`으로 알리고, 면적을 지키는 두 선택지 `area_correction=True`와 `redistancing="interface_preserving"`의 이름을 말합니다. 기본 재거리화는 걸음마다 면적을 조금씩 잃습니다. h = 1/20의 떠오르는 기포는 0.5초에 4.3 %를 말없이 잃었습니다. 결과는 바뀌지 않습니다. [레벨셋과 2상 유동](packages/galerkin/level_set.md#한계).
