# Added

## English

- `galerkin`: **crack-tip J and stress intensity factors with a thermal strain.** `galerkin.fracture.crack_tip_integrals` also takes a `solve_thermoelasticity` result: J and the interaction integrals gain the thermal term α σ_kk ∂θ/∂x1 q (σ_kk the 3D trace), with the stress linear inside each triangle evaluated at the quadrature points, and the material check becomes stress = D (ε − ε^th). A result of another plane or material, a snapshot of another mesh and region tables are refused. On a notched mesh a uniform temperature change gives J and K of 5e-10 to 9e-10 of their scales rather than zero (the notch face's offset), above the registered 1e-10, and for a thermal plus shear load whose K_II partly cancel, J against K differs by 2.4e-2 in plane strain (registered 2e-2); both are stated in the docs. [Fracture](docs/packages/galerkin/fracture2d.md#a-thermal-strain).

## 한국어

- `galerkin`: **열변형이 있는 균열 끝 J와 응력 확대 계수.** `galerkin.fracture.crack_tip_integrals`가 `solve_thermoelasticity` 결과도 받습니다. J와 상호 적분에 열항 α σ_kk ∂θ/∂x1 q(σ_kk는 3D 대각합)가 더해지고, 삼각형 안에서 선형인 응력을 적분점에서 계산하며, 재료 검사는 응력 = D (ε − ε^th)가 됩니다. 다른 평면 상태나 물성의 결과, 다른 메시의 스냅숏, 영역 표는 거부합니다. 노치 메시에서 균일 온도 변화의 J와 K는 0이 아니라 척도의 5e-10에서 9e-10으로(노치 면의 어긋남) 등록 기준 1e-10보다 크고, K_II가 부분적으로 상쇄되는 열 더하기 전단 하중에서는 평면 변형률의 J와 K 차이가 2.4e-2입니다(등록 기준 2e-2). 둘 다 문서에 적었습니다. [파괴](packages/galerkin/fracture2d.md#열변형).
