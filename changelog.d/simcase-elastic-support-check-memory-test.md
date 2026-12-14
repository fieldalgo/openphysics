# Changed

## English

- simcase tests: the support check of `solve_linear_elastic3d` is held to memory that does not grow with the square of the prescribed components (8,002 components: 1.7 MB at peak against 512 MB for an m x m matrix), and its free motions are compared with those of the full SVD it replaced.

## 한국어

- simcase 시험: `solve_linear_elastic3d`의 지지 검사가 지정 성분 수의 제곱으로 메모리를 쓰지 않는지 확인합니다(성분 8,002개: 최대 1.7 MB, m x m 행렬이면 512 MB). 자유 운동이 바꾸기 전의 전체 SVD와 같은지도 비교합니다.
