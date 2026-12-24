# Changed

## English

- galerkin: **the large-displacement frame solver assembles sparse tangents above 3000 free unknowns.** The element tangents go into one fixed pattern, dense up to the limit and CSC above it (equal bit for bit), so no dense matrix of the free unknowns is made there, and only the last converged state keeps its tangent and factorization. A load step of a space grid with 3,264 free unknowns peaked at 449 MB of arrays and now at 28 MB. Paths are unchanged within 1e-9. [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **큰 변위 골조 풀이가 자유 미지수 3000개 위에서 희소 접선을 조립합니다.** 요소 접선은 고정된 패턴 하나로 들어가며, 한계까지는 밀집, 그 위는 CSC입니다(비트 단위로 같음). 그래서 그 위에서는 자유 미지수의 밀집 행렬을 만들지 않고, 마지막 수렴 상태만 접선과 분해를 지닙니다. 자유 미지수 3,264개인 공간 격자의 하중 단계 하나는 배열 449 MB에서 28 MB로 줄었습니다. 경로는 1e-9 안에서 그대로입니다. [3D 골조](packages/galerkin/frame3d.md).
