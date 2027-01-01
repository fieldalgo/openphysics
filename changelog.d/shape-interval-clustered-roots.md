# Fixed

## English

- `galerkin`: **the admissible interval of a 3D shape motion stays inside the true one at a clustered root on every platform.** A triple root (a uniform contraction) splits under rounding; macOS's eigenvalue solver split it into a real root above it and a complex pair that did not count, and the bound came out 3.4e-6 of the root past it, admitting an inverted step. Each root of a cluster now moves toward zero by the cluster's spread. [Shape derivatives](docs/packages/galerkin/shape_derivative.md).

## 한국어

- `galerkin`: **3D 형상 운동의 허용 구간이 어느 플랫폼에서나 겹근에서 참 구간 안에 머뭅니다.** 삼중근(균일 수축)은 반올림으로 갈라지는데, macOS의 고윳값 풀이는 그것을 근보다 위의 실근과 세지 않는 복소 쌍으로 갈라서 경계가 근을 3.4e-6 넘었고 뒤집힌 걸음을 허용했습니다. 이제 겹근의 각 근을 그 퍼짐만큼 0 쪽으로 옮깁니다. [형상 미분](packages/galerkin/shape_derivative.md).
