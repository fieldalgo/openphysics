# Fixed

## English

- `galerkin.topology_optimization3d`: **`method="mma"` no longer returns the start as a converged design.** The method adds an absolute regularization of 1e-5 to the gradient of the compliance, which is in joules. For small parts or light loads (a 2 × 1 × 0.5 mm cantilever under 1 MPa) it exceeded the gradient, and the run stopped after one update as `converged` with the uniform start. The gradient is now divided by its largest entry at the first design, so the design depends neither on the units nor on the size of the load: within 1.5e-11 from 1 µm to 1 km and from 1 Pa to 1 MPa. Designs of `method="mma"` change; the compliance of the documented cantilever stays at 1,092.82 J. The optimality residual of the convex bar at the registered stop is now 1.46e-2 against a threshold of 5e-3 (registered, not met; it held before only by the path taken) and 4.1e-3 with a stop of 3e-4. The default `method="oc"` is bit-identical. [Moving asymptotes](docs/packages/galerkin/topology_optimization3d.md#moving-asymptotes-third-registration).

## 한국어

- `galerkin.topology_optimization3d`: **`method="mma"`가 더는 처음 설계를 수렴한 답으로 돌려주지 않습니다.** 이 방법은 줄 단위인 순응도 기울기에 절댓값 1e-5의 규제항을 더합니다. 작은 부품이나 가벼운 하중(1 MPa를 받는 2 × 1 × 0.5 mm 외팔보)에서는 규제항이 기울기보다 커서, 갱신 한 번 만에 균일한 처음 설계를 `converged`로 돌려줬습니다. 이제 기울기를 첫 설계에서의 최댓값으로 나누므로 설계가 단위에도 하중 크기에도 좌우되지 않습니다(1 µm–1 km, 1 Pa–1 MPa에서 1.5e-11 안). `method="mma"`의 설계는 바뀌며, 문서에 있는 외팔보의 순응도는 1,092.82 J 그대로입니다. 볼록 막대의 최적성 잔차는 등록된 멈춤에서 문턱 5e-3에 대해 1.46e-2가 됐고(등록, 미충족; 전에는 반복 경로 덕분에 충족), 멈춤이 3e-4이면 4.1e-3입니다. 기본값 `method="oc"`는 비트까지 같습니다. [이동 점근선](packages/galerkin/topology_optimization3d.md#이동-점근선세-번째-등록).
