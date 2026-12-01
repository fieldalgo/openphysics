# Changed

## English

- `meshine`: **`refine` builds its triangle adjacency graph as a SciPy `coo_array` instead of a `coo_matrix`**, so it raises no deprecation warning on the SciPy 2.0 development release. The node indices stay 32-bit whenever they fit, as `coo_matrix` chose them, because the connected-components routine of SciPy 1.11 accepts no other index type; the refined meshes are bit-for-bit the same on SciPy 1.18.1. [Development guide](docs/development.md).

## 한국어

- `meshine`: **`refine`이 삼각형 인접 그래프를 `coo_matrix` 대신 SciPy `coo_array`로 만듭니다.** 따라서 SciPy 2.0 개발판에서 폐기 경고를 내지 않습니다. SciPy 1.11의 연결 성분 루틴이 다른 색인 형식을 받지 않으므로, 노드 색인은 `coo_matrix`가 고르던 대로 들어맞는 한 32비트로 둡니다. 세분한 격자는 SciPy 1.18.1에서 비트 단위로 같습니다. [개발 안내](development.md).
