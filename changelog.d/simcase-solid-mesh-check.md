# Added

## English

- `simcase`: **`results.mesh_check` for `thermal.steady3d` and `mechanics.elasticity3d`** solves the document again with every tetrahedron split in eight. It gives the change of the temperature or the displacement as a number, without a verdict, and says whether a finer mesh would settle the largest stress or heat flux, from the edges and borders along which the exact value has no upper limit. The size of the finer mesh is counted and its memory estimated before it is made; above 4,096 MB, or 80 % of the free memory, the check is refused with the mesh size that would pass. Off by default, and the results are the same bits with and without it. [3D documents](docs/packages/simcase/mesh_check.md#3d-documents).
- `galerkin`: `solve_steady_heat_3d(..., direct_fallback=False)` raises an error where the iteration is not accepted, instead of a factorization. [Linear solve](docs/packages/galerkin/thermal3d.md#without-a-factorization-direct_fallbackfalse).

## 한국어

- `simcase`: **`thermal.steady3d`와 `mechanics.elasticity3d`의 `results.mesh_check`**는 모든 사면체를 여덟으로 나누어 문서를 다시 풉니다. 온도나 변위의 변화를 판정 없이 숫자로 알려 주고, 정확한 값에 상한이 없는 모서리선과 경계선에서 메시를 더 곱게 하면 최대 응력이나 최대 열유속이 자리 잡을지 알려 줍니다. 더 고운 메시를 만들기 전에 크기를 세고 메모리를 추정하며, 4,096 MB나 남은 메모리의 80 %를 넘으면 통과할 수 있는 메시 크기와 함께 거부합니다. 기본값은 꺼짐이고 켜든 끄든 결과는 비트까지 같습니다. [3D 문서](packages/simcase/mesh_check.md#3d-문서).
- `galerkin`: `solve_steady_heat_3d(..., direct_fallback=False)`는 반복이 받아들여지지 않으면 분해하지 않고 오류를 냅니다. [선형 풀이](packages/galerkin/thermal3d.md#분해-없이-풀기direct_fallbackfalse).
