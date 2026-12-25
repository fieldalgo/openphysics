# Added

## English

- `galerkin`: `solve_two_phase_flow` warns (`AreaChangeWarning`) when the smaller of the two phases has lost or gained more than 1 % of its area by the end of the run, not counting what crossed the boundary, and names the two options that keep it, `area_correction=True` and `redistancing="interface_preserving"`. The default redistancing loses a little area in every step: a rising bubble at h = 1/20 loses 4.3 % in 0.5 s without a word. Results do not change. [Level sets and two-phase flow](docs/packages/galerkin/level_set.md#limits).
- `galerkin`: `area_correction=True` says that the result is wrong when more than 1 % of the smaller phase crossed the boundary, because it puts back what left. [Level sets and two-phase flow](docs/packages/galerkin/level_set.md#limits).
- `galerkin`: redistancing with `interface_preserving` no longer depends on the unit of length where the interface passes exactly through mesh nodes. The sign of a value that is only rounding decided which nodes were kept, and one redistancing could move by a tenth of an element. Other results keep every bit. [Level sets and two-phase flow](docs/packages/galerkin/level_set.md).

## 한국어

- `galerkin`: `solve_two_phase_flow`가 끝났을 때 두 상 가운데 작은 쪽이 경계로 드나든 양을 빼고도 면적의 1 %를 넘게 잃거나 얻었으면 `AreaChangeWarning`으로 알리고, 면적을 지키는 두 선택지 `area_correction=True`와 `redistancing="interface_preserving"`의 이름을 말합니다. 기본 재거리화는 걸음마다 면적을 조금씩 잃습니다. h = 1/20의 떠오르는 기포는 0.5초에 4.3 %를 말없이 잃었습니다. 결과는 바뀌지 않습니다. [레벨셋과 2상 유동](packages/galerkin/level_set.md#한계).
- `galerkin`: `area_correction=True`로 풀 때 작은 상의 1 %를 넘게 경계로 드나들었으면 결과가 틀렸다고 알립니다. 나간 양을 도로 채우기 때문입니다. [레벨셋과 2상 유동](packages/galerkin/level_set.md#한계).
- `galerkin`: `interface_preserving` 재거리화가 계면이 메시 절점을 정확히 지나는 곳에서 길이 단위에 따라 달라지지 않습니다. 반올림뿐인 값의 부호가 어느 절점을 지킬지 정해서, 재거리화 한 번에 요소의 10분의 1까지 달라질 수 있었습니다. 그 밖의 결과는 비트까지 그대로입니다. [레벨셋과 2상 유동](packages/galerkin/level_set.md).
