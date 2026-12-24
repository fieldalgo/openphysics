# Added

## English

- `galerkin.phase_change3d`: **a bound warning.** After a solve, every nodal temperature is compared with the range of the start, prescribed and ambient temperatures. A side is checked only when no source or inward flux of that sign adds or removes heat. An excursion issues `PhaseChange3DBoundWarning`, whose text names the possible causes in this run: obtuse dihedral angles, convection with h Δx/k > 1 (the consistent face mass, k of the region behind the face) and `lumped_mass=False`. The new result field `temperature_bounds` holds the bounds, the checked sides, the extremes and the causes. Registered checks: an independent review's perturbed bar warns (1.31 K below), strong convection on a plain box mesh warns (22.7 K above at h Δx/k = 25.7), the consistent mass warns (0.78 K below), and a plain box mesh does not. Registered, not met: the S case at n = 16 on the mapped octant also warns, 1.5e-3 K above its bound ([bound warning](docs/packages/galerkin/phase_change3d.md#bound-warning)).

## 한국어

- `galerkin.phase_change3d`: **범위 경고를 더합니다.** 풀이가 끝나면 모든 노드 온도를 시작·지정·주변 온도의 범위와 비교합니다. 그 부호의 열원이나 내향 열유속이 열을 더하거나 빼지 않을 때만 그쪽을 검사합니다. 벗어나면 `PhaseChange3DBoundWarning`을 내고, 그 문구는 이 실행의 가능한 원인을 적습니다: 둔각 이면각, h Δx/k > 1인 대류(일관 면 질량, k는 면 뒤 영역의 값), `lumped_mass=False`. 새 결과 필드 `temperature_bounds`에 범위, 검사한 쪽, 극값, 원인이 들어 있습니다. 등록한 검사: 독립 검토의 흔든 막대는 경고하고(1.31 K 아래), 단순한 상자 메시의 강한 대류도 경고하며(h Δx/k = 25.7에서 22.7 K 위), 일관 질량도 경고하고(0.78 K 아래), 단순한 상자 메시는 경고하지 않습니다. registered, not met: 사상한 팔분 구의 n = 16 S도 범위보다 1.5e-3 K 위로 경고합니다([범위 경고](packages/galerkin/phase_change3d.md#범위-경고)).
