# Added

## English

- `galerkin`: **a 3D elastic result says how it was solved.** `Elasticity3DResult.solver_path` is a read-only `{preconditioner, iterations, factorized}`. It gives the iteration's preconditioner ("diagonal" or "amg", None when nothing was iterated), its iterations over the solve's right-hand sides, and whether a factorization solved the system. It is filled by `solve_elasticity_3d`, `solve_thermoelasticity_3d` and `ThermoelasticOperator3D.solve`, on linear and ten-node meshes. Every other field is the same, bit for bit. `simcase` Studio writes it to a CAD record at `element_order` 2 as `solver`, after `mesh` (CAD document version 16 section 15.5). An order 1 record does not carry it, so order 1 records are unchanged.

## 한국어

- `galerkin`: **3D 탄성 결과가 어떻게 풀렸는지 알려 줍니다.** `Elasticity3DResult.solver_path`는 읽기 전용 `{preconditioner, iterations, factorized}`입니다. 반복의 전처리기("diagonal" 또는 "amg", 반복하지 않았으면 None), 풀이의 우변들에 걸친 반복 수, 인수분해로 풀었는지를 줍니다. `solve_elasticity_3d`, `solve_thermoelasticity_3d`, `ThermoelasticOperator3D.solve`가 선형 메시와 10절점 메시에서 채웁니다. 다른 필드는 모두 비트까지 같습니다. `simcase` Studio는 `element_order` 2 CAD 기록에 이 값을 `mesh` 다음의 `solver`로 씁니다(CAD 문서 버전 16 15.5절). order 1 기록에는 넣지 않으므로 order 1 기록은 그대로입니다.
