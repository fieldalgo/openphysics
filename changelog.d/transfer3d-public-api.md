# Added

## English

- `galerkin`: **field transfer between tetrahedral meshes is public.** `galerkin.coupling.transfer3d` exports `interpolate_p1`, `transfer_conservative`, `TransferRefused`, `Interpolated` and `Conserved` ([coupling layer](docs/packages/galerkin/coupling.md#transfer-between-tetrahedral-meshes)). The outside-point limit is the keyword-only, required `outside_distance_limit`, a length in the meshes' unit given for all bodies or per body index; a string or a negative value is refused. The meshes are `source_mesh` and `target_mesh`. Behaviour is unchanged.
- `physmat`: **the quantity `outside_distance_limit`** (m, an api length of at least 0) joins the registry for that limit.

## 한국어

- `galerkin`: **사면체 메시 사이 필드 전달을 공개합니다.** `galerkin.coupling.transfer3d`가 `interpolate_p1`, `transfer_conservative`, `TransferRefused`, `Interpolated`, `Conserved`를 내보냅니다([연성 층](packages/galerkin/coupling.md#사면체-메시-사이-전달)). 밖에 놓인 점의 한도는 키워드 전용 필수 인수 `outside_distance_limit`로, 메시 단위의 길이를 모든 바디에 하나 또는 바디 번호별로 줍니다. 문자열이나 음수는 거부합니다. 두 메시는 `source_mesh`와 `target_mesh`입니다. 동작은 그대로입니다.
- `physmat`: 그 한도를 위한 **양 `outside_distance_limit`**(m, 0 이상의 api 길이)를 등록부에 더합니다.
