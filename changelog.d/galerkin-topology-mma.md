# Added

## English

- `galerkin`: **Moving asymptotes and an optimality residual for 3D topology optimization.** `optimize_compliance_3d(..., method="mma")` updates the design by Svanberg's method of moving asymptotes instead of the optimality criteria (still the default, with unchanged results). Every run records `optimality_residual`, the relative first-order (KKT) residual, and `optimality_tolerance` stops on it with reason `optimal`. Checked against Svanberg's published cantilever, the closed-form optimum of a convex bar and stored NLopt 2.11.0 values. The fine-mesh convergence by the design-change rule, the mesh-to-mesh compliance agreement and the fine-bar residual were registered and not met; the numbers are in the [contract, validation and limits](docs/packages/galerkin/topology_optimization3d.md#moving-asymptotes-third-registration).

## 한국어

- `galerkin`: **3D 위상 최적화에 이동 점근선과 최적성 잔차.** `optimize_compliance_3d(..., method="mma")`는 최적성 기준(여전히 기본이며 결과는 그대로) 대신 Svanberg의 이동 점근선 방법으로 설계를 갱신합니다. 모든 실행은 상대 1차(KKT) 잔차 `optimality_residual`을 기록하고, `optimality_tolerance`를 주면 그 값에서 `optimal` 이유로 멈춥니다. Svanberg의 발표된 외팔보, 볼록 막대의 닫힌 꼴 최적해, 저장된 NLopt 2.11.0 값과 비교했습니다. 세밀 메시의 설계 변화 규칙 수렴, 메시 사이 순응도 일치, 세밀 막대의 잔차는 등록했으나 충족하지 못했으며 숫자는 [계약, 검증, 한계](packages/galerkin/topology_optimization3d.md#이동-점근선세-번째-등록)에 있습니다.
