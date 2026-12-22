# Fixed

## English

- galerkin: **the chunked P1 assembly keeps complex coefficients.** Above 131,072 tetrahedra, `assemble_stiffness_3d`, `assemble_mass_3d` and the vector assembly stored only the real part of complex element values, with a ComplexWarning as the only sign. `solve_acoustic_pressure_3d(..., narrow_regions=...)` and the simcase kind `acoustics.pressure3d` with `narrow_ducts` therefore lost the wall losses on P1 meshes of that size (since 2026-12-20; the public assembly functions since 2026-12-18). The matrix is now complex when any element value is, a complex value can no longer be cast into a real matrix, and real matrices are unchanged bit for bit. [3D acoustics](docs/packages/galerkin/acoustics3d.md#criteria-and-results).

## 한국어

- galerkin: **청크 P1 조립이 복소 계수를 유지합니다.** 사면체 131,072개를 넘으면 `assemble_stiffness_3d`, `assemble_mass_3d`와 벡터 조립이 복소 요소 값의 실수부만 저장했고, 표시는 ComplexWarning뿐이었습니다. 그래서 그 크기의 P1 메시에서 `solve_acoustic_pressure_3d(..., narrow_regions=...)`와 `narrow_ducts`가 있는 simcase 종류 `acoustics.pressure3d`가 벽 손실을 잃었습니다(2026-12-20부터; 공개 조립 함수는 2026-12-18부터). 이제 요소 값 하나라도 복소이면 행렬이 복소가 되고, 복소 값이 실수 행렬로 바뀌는 일은 더 없으며, 실수 행렬은 비트 단위로 그대로입니다. [3D 음향](packages/galerkin/acoustics3d.md#판정과-결과).
