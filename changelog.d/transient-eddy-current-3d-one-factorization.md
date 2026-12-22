# Changed

## English

- `galerkin`: **the 3D transient eddy-current engine holds one factorization at a time.** The backward-Euler step matrix's sparse LU is released before BDF2's is built (the schedule never returns to it), so the direct solve's peak memory is about that of one factorization instead of two. Results are unchanged bit for bit. [3D transient eddy currents](docs/packages/galerkin/transient_eddy_current_3d.md#formulation).

## 한국어

- `galerkin`: **3D 과도 와전류 엔진은 인수분해를 한 번에 하나만 듭니다.** BDF2의 희소 LU를 만들기 전에 후진 Euler 걸음 행렬의 것을 놓으므로(일정은 그것으로 돌아가지 않음), 직접 풀이의 최대 메모리가 인수분해 둘이 아니라 하나 정도입니다. 결과는 비트 단위로 그대로입니다. [3D 과도 와전류](packages/galerkin/transient_eddy_current_3d.md#정식화).
