# Changed

## English

- `galerkin`: `tests/galerkin/modes_dense_fronts_compare.py` compares the 3D natural-frequency solve
  (`solve_structural_modes_3d`) of two source trees, one solve per process under a resident-memory limit, against
  criteria fixed before any result: answers bit for bit below the dissection threshold, frequencies within ten times
  their rounding estimate and shapes within 1e-8 above it, and the memory and time of the large parts. See [the
  structural modes page](docs/packages/galerkin/structural_modes3d.md).

## 한국어

- `galerkin`: `tests/galerkin/modes_dense_fronts_compare.py`는 두 소스 트리의 3D 고유 진동수 풀이
  (`solve_structural_modes_3d`)를 견줍니다. 상주 메모리 한도 아래 프로세스마다 풀이 하나를 하며, 결과 전에 정한 기준으로
  봅니다. 분할 문턱 아래에서는 답이 비트 단위로 같고, 그 위에서는 진동수가 반올림 추정의 10배 안, 모양이 1e-8 안이며,
  큰 부품의 메모리와 시간을 봅니다. [구조 모드 쪽](packages/galerkin/structural_modes3d.md)을 보십시오.
