# Added

## English

- `simcase`, `galerkin`: **a guide says which numbers two meshes can and cannot judge.** Reactions, flow rates, heat leaving a source and port currents are fixed by the given data and agree on any mesh, while displacements or stresses beside them can be far off. The shared `simcase._two_meshes.compare_meshes` calls a number that changes by less than 1e-9 not judged instead of resolved. The energy-balance warnings of the 2D conjugate and buoyant types name the temperatures as what to compare. No result changes. [Comparing two meshes](docs/packages/simcase/comparing_two_meshes.md).

## 한국어

- `simcase`, `galerkin`: **두 메시로 판단할 수 있는 수와 없는 수를 안내합니다.** 반력, 유량, 열원에서 나가는 열, 포트 전류는 주어진 데이터가 정하므로 어떤 메시에서도 같지만, 그 옆의 변위나 응력은 크게 틀릴 수 있습니다. 공용 함수 `simcase._two_meshes.compare_meshes`는 1e-9보다 적게 변한 수를 해상되었다고 하지 않고 판단하지 않습니다. 2차원 공액 열전달과 부력 유동의 에너지 수지 경고는 비교할 수로 온도를 듭니다. 결과는 바뀌지 않습니다. [두 메시 비교](packages/simcase/comparing_two_meshes.md).
