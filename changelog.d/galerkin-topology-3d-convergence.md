# Changed

## English

- `galerkin`: **Topology optimization updates are about 3× faster on 3D meshes, with the same results to rounding.** The minimum-compliance state solve of `galerkin.topology_optimization3d` and `galerkin.topology_optimization` factors the reduced stiffness with a symmetric minimum-degree ordering, and the optimality-criteria bisection uses the filtered volume as a linear function. One update on 36,864 tetrahedra takes 1.2 s instead of 3.75 s. Against the previous code after 300 updates, compliances agree within 1e-12 and designs within 3e-9. The 3D cantilever that stopped at 300 updates converges with `iteration_limit` about 600. The converged coarse and fine designs still differ in compliance by more than the registered 5e-2 at the small filter radius, and at a larger radius the fine mesh did not converge within 1,500 updates; the numbers are in the [contract, validation and limits](docs/packages/galerkin/topology_optimization3d.md#convergence-and-time-second-registration).

## 한국어

- `galerkin`: **위상 최적화 갱신이 3D 메시에서 약 3배 빨라졌고 결과는 반올림 수준까지 같습니다.** `galerkin.topology_optimization3d`와 `galerkin.topology_optimization`의 최소 순응도 상태 풀이가 축소 강성을 대칭 최소 차수 순서로 분해하고, 최적성 기준 이분법은 걸러진 체적을 선형 함수로 씁니다. 사면체 36,864개에서 갱신 한 번이 3.75 s에서 1.2 s가 됩니다. 이전 코드와 300번 갱신 뒤 순응도는 1e-12, 설계는 3e-9 안에서 같습니다. 300번에서 멈췄던 3D 외팔보는 `iteration_limit`을 약 600으로 주면 수렴합니다. 작은 필터 반지름에서는 수렴한 거친 설계와 세밀한 설계의 순응도 차가 여전히 등록한 5e-2보다 크고, 더 큰 반지름에서는 세밀 메시가 1,500번 안에 수렴하지 않았으며, 숫자는 [계약, 검증, 한계](packages/galerkin/topology_optimization3d.md#수렴과-시간두-번째-등록)에 있습니다.
