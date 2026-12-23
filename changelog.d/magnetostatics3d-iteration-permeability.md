# Fixed

## English

- `galerkin`, `simcase`: **`hx-pcg` is accepted beside iron of a large permeability.** From `mu_r` of about 1e4 the 3D magnetostatic iteration ran to its end and was then dropped for the direct solve, or refused where memory did not allow one. Its corrections now start from the flux density of each tetrahedron, which lowers their rounding about a hundred times, and the accepted size follows the ratio of the permeabilities up to 1e-10. Its answers at usual permeabilities change at rounding level (up to 1.3e-12 of B at `mu_r` = 1e3). The summary and a refusal give that limit, and the summary an estimate of the error of B (`estimated_error`), which at `mu_r` = 1e6 was measured up to 2e-10 ([details](docs/packages/galerkin/magnetostatics_3d.md#large-permeabilities)).
- `simcase`: the page of [3D magnetics](docs/packages/simcase/em_magnetic3d.md#large-models) records that the memory estimate missed its registered accuracy, and that the memory of an `hx-pcg` solve itself is not checked; the note before a tight direct solve says that the estimate can be low.

## 한국어

- `galerkin`, `simcase`: **투자율이 큰 철 옆에서도 `hx-pcg`가 받아들여집니다.** `mu_r`이 약 1e4 이상이면 3D 정자기의 반복 풀이가 끝까지 돌고도 버려져 직접 풀이로 돌아가거나, 메모리가 모자라면 거부되었습니다. 이제 보정을 사면체마다의 자속밀도에서 구해 반올림 오차가 약 100분의 1로 줄었고, 받아들이는 크기는 투자율의 비에 따라 1e-10까지 커집니다. 보통 투자율에서도 `hx-pcg`의 답은 반올림 수준에서 바뀝니다(`mu_r` 1e3에서 B의 1.3e-12까지). 요약과 거부 문장에 그 한계가 나오고, 요약에는 B의 오차 추정(`estimated_error`)도 있습니다. `mu_r` 1e6에서 잰 오차는 2e-10까지였습니다([자세히](packages/galerkin/magnetostatics_3d.md#큰-투자율)).
- `simcase`: [3D 자기](packages/simcase/em_magnetic3d.md#큰-모델) 문서에 메모리 어림이 등록한 정확도를 채우지 못한 것과 `hx-pcg` 풀이 자체의 메모리는 검사하지 않는 것을 적었습니다. 메모리가 빠듯한 직접 풀이의 알림은 어림이 작을 수 있다고 말합니다.
