# Added

## English

- `galerkin`: **2D topology optimization for minimum compliance.** `galerkin.topology_optimization.optimize_compliance` places a given fraction of material in a plane elastic body for the stiffest response to its loads (SIMP stiffness law, density filter of fixed physical radius, optimality-criteria update), and `evaluate_compliance` gives the compliance and its design derivative for other optimizers. Checked against a closed-form optimum with a discrete lower bound, scikit-fem stored values and galerkin's JAX derivative path; the finite-difference criterion, the compliance part of the JAX comparison and convergence on the finer beam were registered and not met, with their numbers in the [contract, validation and limits](docs/packages/galerkin/topology_optimization.md).

## 한국어

- `galerkin`: **최소 순응도 2D 위상 최적화.** `galerkin.topology_optimization.optimize_compliance`는 주어진 비율의 재료를 평면 탄성체에 배치해 하중에 가장 단단한 응답을 찾고(SIMP 강성 법칙, 물리 반지름이 고정된 밀도 필터, 최적성 기준 갱신), `evaluate_compliance`는 다른 최적화기를 위해 순응도와 설계 도함수를 줍니다. 이산 하계가 있는 닫힌 꼴 최적해, scikit-fem 저장값, galerkin의 JAX 미분 경로와 비교했고, 유한 차분 기준, JAX 비교의 순응도 부분, 세밀한 보의 수렴은 등록했으나 충족하지 못했으며 숫자는 [계약, 검증, 한계](packages/galerkin/topology_optimization.md)에 있습니다.
