# Added

## English

- `galerkin`: **3D elasticity and thermoelasticity of orthotropic and fully anisotropic solids.** `solve_elasticity_3d`, `solve_thermoelasticity_3d`, `ThermoelasticOperator3D` and `solve_thermoelasticity_history_3d` take `elasticity_tensor` ((6, 6) Pa, by region name or by tetrahedron) in place of the two moduli, with six-component thermal expansion, on linear and ten-node tetrahedra, with bonds, elastic interfaces, section resultants and the iterative and AMG solves. `galerkin.anisotropic_material` builds orthotropic tensors and turns them from the material axes. Tensors that are not symmetric or not positive definite, impossible Poisson's ratios and ambiguous materials are refused with the offending values. Criteria registered before the implementation, all met: exact fields to 1.9e-11 or better, second-order convergence on a triclinic Stroh field, a cylindrically orthotropic tube to 0.58 %, [0/90] warpage to 0.18 %, a scikit-fem weak form to 1.4e-14. Solves without `elasticity_tensor` give the same bytes. [Page](docs/packages/galerkin/anisotropic_elasticity3d.md).

## 한국어

- `galerkin`: **직교 이방·일반 이방 고체의 3D 탄성과 열탄성**을 더했습니다. `solve_elasticity_3d`, `solve_thermoelasticity_3d`, `ThermoelasticOperator3D`, `solve_thermoelasticity_history_3d`가 두 탄성 상수 대신 `elasticity_tensor`((6, 6) Pa, 영역 이름별 또는 사면체별)와 여섯 성분 열팽창을 받습니다. 선형·10절점 사면체, 결합면, 탄성 계면, 단면 합력, 반복·AMG 풀이에서 씁니다. `galerkin.anisotropic_material`은 직교 이방 텐서를 만들고 재료 축에서 돌립니다. 대칭이나 양의 정부호가 아닌 텐서, 있을 수 없는 푸아송비, 모호한 재료는 해당 값을 알리며 거부합니다. 구현 전에 등록한 기준을 모두 충족했습니다. 엄밀한 장은 1.9e-11 이내, 삼사정 Stroh 장에서 2차 수렴, 원통 직교 이방 관 0.58 %, [0/90] 휨 0.18 %, scikit-fem 약형식 1.4e-14입니다. `elasticity_tensor`를 주지 않은 풀이는 바이트까지 같습니다. [문서](packages/galerkin/anisotropic_elasticity3d.md).
