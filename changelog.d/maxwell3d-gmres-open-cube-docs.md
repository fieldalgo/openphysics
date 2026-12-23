# Changed

## English

- `galerkin` docs: **the page of the 3D Maxwell solver says where `solver="gmres"` does not converge.** A vacuum cube with a TE10 port and five absorbing faces is refused after 3,000 iterations at both sizes tried, 0.04 and 0.06 m (100,332 free edges); no field is returned, and the direct solve handles the larger one in 6.1 GiB. [Driven 3D electric field, iterative solver](docs/packages/galerkin/maxwell3d.md#iterative-solver-gmres).

## 한국어

- `galerkin` 문서: **3D Maxwell 풀이 페이지가 `solver="gmres"`가 수렴하지 않는 경우를 밝힙니다.** TE10 포트와 흡수 면 다섯이 있는 진공 정육면체는 시도한 두 크기, 0.04 m와 0.06 m(자유 변 100,332개)에서 모두 3,000회 뒤 거부됩니다. 장은 돌려주지 않으며, 큰 쪽은 직접 풀이가 6.1 GiB로 풉니다. [구동 3D 전기장, 반복 풀이](packages/galerkin/maxwell3d.md#반복-풀이gmres).
