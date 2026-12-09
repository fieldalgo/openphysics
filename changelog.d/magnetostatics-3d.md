# Added

## English

- `galerkin`: **3D linear magnetostatics on Nédélec tetrahedra (internal module).** `galerkin.magnetostatics3d` solves `curl(nu curl A) = J` with lowest-order edge elements, a tree–cotree gauge, flux walls (`n x A` prescribed) and natural magnetic walls, and region `mu_r`. Sources are refused unless discretely divergence free; two builders make them so: the DC conduction distribution in a conductor (terminals on flux walls, or a cut for a closed loop) and `J = curl(Pi T)`. `inductance_matrix_3d` returns the linkage and energy matrices in H, equal to ≤ 1.8e-13 on every validation mesh. Validated on a toroid (exact), a coaxial line and its 2D twin, a permeable sphere and two thin rings against a Neumann integral, and against scikit-fem; uniform meshes stop at about 3e5 unknowns on 16 GB. [3D magnetostatics](docs/packages/galerkin/magnetostatics_3d.md).

## 한국어

- `galerkin`: **Nédélec 사면체 위 3D 선형 정자기(내부 모듈).** `galerkin.magnetostatics3d`가 최저차 변 요소, 트리–코트리 게이지, 자속 벽(`n x A` 지정)과 자연 자기 벽, 영역별 `mu_r`로 `curl(nu curl A) = J`를 풉니다. 이산적으로 발산 0이 아닌 원천은 거부하며, 두 생성 함수가 이를 보장합니다: 도체의 직류 전도 분포(자속 벽 위 단자, 또는 닫힌 고리의 절단면)와 `J = curl(Pi T)`. `inductance_matrix_3d`는 H 단위 쇄교·에너지 행렬을 돌려주고, 모든 검증 메시에서 둘은 1.8e-13 안에서 같습니다. 토로이드(정확), 동축선과 그 2D 짝, 투자율 구, Neumann 적분과 비교한 가는 고리 둘, scikit-fem과 대조했습니다. 균일 메시는 16 GB에서 미지수 약 3e5까지입니다. [3D 정자기](packages/galerkin/magnetostatics_3d.md).
