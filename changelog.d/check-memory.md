# Fixed

## English

- `galerkin`, `simcase`: **the checks for too stiff linear cells and for large deformation no longer set the peak memory of a big 3D stress run.** They took arrays of every cell at once: 610 MiB for 1.2 million tetrahedra, on top of the result. They now go through the cells in blocks; every number and warning is the same, bit for bit. A thermoelastic document of 646,425 unknowns peaks at the size it had before the checks.

## 한국어

- `galerkin`, `simcase`: **너무 뻣뻣한 선형 요소와 큰 변형을 찾는 검사가 큰 3D 응력 해석의 최대 메모리를 더는 늘리지 않습니다.** 모든 요소의 배열을 한꺼번에 만들어, 사면체 120만 개에서 결과 위에 610 MiB를 더 썼습니다. 이제 요소를 묶음으로 나누어 계산하며, 모든 수와 경고가 비트까지 같습니다. 미지수 646,425개의 열탄성 문서는 최대 메모리가 이 검사들이 생기기 전과 같습니다.
