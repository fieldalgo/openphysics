# Fixed

## English

- `galerkin`: **the material cavity refuses a growing or non-positive eigenvalue only among the candidates it returns.** `_nearest_eigenpairs` computes more candidates than its callers keep (the initial solve keeps the requested number nearest the target, a degenerate-group refinement the group's size), and it refused the whole solve when roundoff gave any physical candidate `Im k0^2 < -1e-9 |k0^2|` or `Re k0^2 <= 0`, including one that would have been dropped. The checks now apply to the kept candidates; one among them still refuses the solve with the same message. On the 432 boxes of a copper-wall scan no candidate tripped either check, kept or not, so every result there is bit-for-bit the same. [Material cavity](docs/packages/galerkin/material_cavity.md#numerical-method-and-failure-policy).

## 한국어

- `galerkin`: **재료 공진기가 증가하거나 양수가 아닌 고유값을 반환하는 후보 안에서만 거부합니다.** `_nearest_eigenpairs`는 호출자가 쓰는 것보다 많은 후보를 계산합니다(처음 풀이는 목표에 가장 가까운 요청 개수를, 겹친 무리의 보정은 무리의 크기만큼 씀). 그런데 반올림으로 어떤 물리 후보라도 `Im k0^2 < -1e-9 |k0^2|`이거나 `Re k0^2 <= 0`이면, 버려질 후보였더라도 풀이 전체를 거부했습니다. 이제 이 검사는 쓰는 후보에만 적용하며, 그중 하나가 걸리면 같은 문구로 풀이를 거부합니다. 구리 벽 상자 432개 검사에서는 쓰는 후보든 버리는 후보든 어느 검사에도 걸리지 않았으므로 그 결과는 모두 비트까지 같습니다. [재료 공진기](packages/galerkin/material_cavity.md#수치-방법과-실패-정책).
