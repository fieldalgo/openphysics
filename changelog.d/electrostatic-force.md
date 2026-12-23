# Added

## English

- `galerkin`: **electrostatic forces on conductors and rigid dielectric bodies.** `galerkin.electrostatic_force` returns the force on each body and the force on every node, by virtual work with the Maxwell stress: planar and axisymmetric (P1, P2, curved P2) and 3D (P1). Against closed forms, eccentric cylinders and spheres converge at order 2 (P1) and about 4 (curved P2), and the forces equal scikit-fem's on the same mesh to 5e-14. The force on a body is not the sum of its surface's nodal forces: that sum converges at order 1/3 at a 90° corner and not at all at a zero-thickness edge, and the page gives the numbers. A model in which only one element layer separates the body from what stays in place is refused. [Electrostatic force](docs/packages/galerkin/electrostatic_force.md).

## 한국어

- `galerkin`: **도체와 강체 유전체가 받는 정전기력.** `galerkin.electrostatic_force`가 맥스웰 응력의 가상 일로 물체마다의 힘과 모든 절점의 힘을 냅니다. 평면과 축대칭(P1, P2, 곡선 P2), 3D(P1)를 지원합니다. 닫힌 꼴과 비교해 편심 원통과 편심 구가 2차(P1)와 약 4차(곡선 P2)로 수렴하고, 같은 메시의 scikit-fem과 5e-14까지 같습니다. 물체의 힘은 표면 절점력의 합이 아닙니다. 그 합은 90° 모서리에서 1/3차로 수렴하고 두께 0인 끝에서는 수렴하지 않으며, 숫자를 문서에 적었습니다. 물체와 제자리에 있는 것 사이에 요소가 한 층뿐인 모델은 거부합니다. [정전기력](packages/galerkin/electrostatic_force.md).
