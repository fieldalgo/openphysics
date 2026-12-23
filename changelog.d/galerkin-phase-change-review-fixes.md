# Fixed

## English

- `galerkin.phase_change`: an edge listed twice for `inward_heat_flux` or `convection` (in two tags, twice in one tag, or reversed) was loaded twice, so a flux of 1 J/m entered as 2 J/m. Edges are now validated as `solve_transient_heat` validates them: an edge listed twice, an interior edge, or a flux on an edge whose two nodes are both prescribed is refused ([contract](docs/packages/galerkin/phase_change.md)).

## 한국어

- `galerkin.phase_change`: `inward_heat_flux`나 `convection`에 두 번 나온 변(두 꼬리표, 한 꼬리표 안에서 두 번, 또는 방향을 바꿔)이 두 번 적재되어, 1 J/m의 열유속이 2 J/m로 들어갔습니다. 이제 변을 `solve_transient_heat`와 같이 검사합니다. 두 번 나온 변, 안쪽 변, 두 절점이 모두 지정된 변의 열유속은 거부합니다([계약](packages/galerkin/phase_change.md)).
