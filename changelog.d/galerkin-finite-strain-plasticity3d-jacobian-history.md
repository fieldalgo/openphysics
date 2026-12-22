# Added

## English

- `galerkin`: **det F at every converged load factor of a finite-strain plasticity solve.** `FiniteStrainJ2Plasticity3DResult` gains `jacobian_history` (K, T), the element means of det F at every converged factor (halved increments included); its last row is `jacobian` bit for bit. The other fields are unchanged bit for bit. [3D finite-strain J2 plasticity](docs/packages/galerkin/finite_strain_plasticity3d.md).

## 한국어

- `galerkin`: **대변형 소성 풀이의 수렴한 하중 계수마다의 det F.** `FiniteStrainJ2Plasticity3DResult`에 수렴한 계수마다(반감 증분 포함) det F의 요소 평균인 `jacobian_history` (K, T)가 생깁니다. 마지막 행은 `jacobian`과 비트 단위로 같습니다. 다른 필드는 비트 단위로 그대로입니다. [3D 대변형 J2 소성](packages/galerkin/finite_strain_plasticity3d.md).
