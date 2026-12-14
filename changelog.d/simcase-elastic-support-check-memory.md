# Fixed

## English

- simcase: the support check of `solve_linear_elastic3d` no longer builds a matrix that grows with the square of the prescribed components. It reduces them to a 6 x 6 factor first. A bimetal strip with 11,052 prescribed components had its peak memory raised from 824 MB to 2,066 MB by that matrix; the free motions it names are unchanged.

## 한국어

- simcase: `solve_linear_elastic3d`의 지지 검사가 더는 지정 성분 수의 제곱으로 커지는 행렬을 만들지 않습니다. 먼저 6 x 6 인수로 줄입니다. 지정 성분 11,052개인 바이메탈 띠에서 이 행렬 때문에 최대 메모리가 824 MB에서 2,066 MB로 늘었습니다. 알려 주는 자유 운동은 그대로입니다.
