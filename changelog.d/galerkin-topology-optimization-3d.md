# Added

## English

- `galerkin`: **3D topology optimization for minimum compliance.** `galerkin.topology_optimization3d.optimize_compliance_3d` places a given fraction of material in a solid meshed with P1 tetrahedra for the stiffest response to its loads (SIMP stiffness law, density filter of fixed physical radius, optimality-criteria update), and `evaluate_compliance_3d` gives the compliance and its design derivative for other optimizers. Checked against a closed-form optimum with a discrete lower bound, scikit-fem stored values, galerkin's 3D elasticity and its JAX derivative path, and the 2D function on a thin slab. The volume derivative on a graded box, convergence of the 3D cantilever within 300 updates and the compliance agreement under mesh refinement were registered and not met, with their numbers in the [contract, validation and limits](docs/packages/galerkin/topology_optimization3d.md).

## 한국어

- `galerkin`: **최소 순응도 3D 위상 최적화.** `galerkin.topology_optimization3d.optimize_compliance_3d`는 주어진 비율의 재료를 P1 사면체로 나눈 고체에 배치해 하중에 가장 단단한 응답을 찾고(SIMP 강성 법칙, 물리 반지름이 고정된 밀도 필터, 최적성 기준 갱신), `evaluate_compliance_3d`는 다른 최적화기를 위해 순응도와 설계 도함수를 줍니다. 이산 하계가 있는 닫힌 꼴 최적해, scikit-fem 저장값, galerkin의 3D 탄성과 그 JAX 미분 경로, 얇은 판에서의 2D 함수와 비교했습니다. 등급화된 상자의 체적 도함수, 300번 안의 3D 외팔보 수렴, 메시 세분에서의 순응도 일치는 등록했으나 충족하지 못했으며 숫자는 [계약, 검증, 한계](packages/galerkin/topology_optimization3d.md)에 있습니다.
