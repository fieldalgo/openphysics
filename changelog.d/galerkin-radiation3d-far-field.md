# Added

## English

- `galerkin`: **far field, radiated power and the field at a distance for 3D Whitney fields.** The new `galerkin.radiation3d` takes the edge line integrals of a `maxwell3d`-type solve and an `enclosed` set of tetrahedra, and returns the far-field pattern E_θ, E_φ, the radiated power, the directivity and the free-space field at given points, from the equivalent currents n×H and −n×E on the surface around them. The surface functionals are volume integrals over one layer of tetrahedra (consistent flux), so no one-sided curl is taken. `solve_edge_current_3d` drives the `maxwell3d` operator (without ports) with filament currents along mesh edges, as a validation drive, not a general source model. Registered before measurement: a 0.2-wavelength dipole and a square loop against closed forms (pattern errors 9.6e-4 and 1.7e-3 at λ/30, order 1.98), surface invariance, the field at 1 m and 3 m, and energy balance with dielectric loss (2.3e-2) are met; the boundary-distance criterion B1 on the input power is registered, not met (0.0435 > 0.0370). The absorbing boundaries are unchanged. [Radiated fields in 3D](docs/packages/galerkin/radiation3d.md).

## 한국어

- `galerkin`: **3D Whitney 장의 원거리장, 방사 전력, 지정 거리 전계.** 새 `galerkin.radiation3d`는 `maxwell3d`류 풀이의 모서리 선적분과 `enclosed` 사면체 집합을 받아, 그 둘레 면의 등가 전류 n×H, −n×E로 원거리장 패턴 E_θ·E_φ, 방사 전력, 지향성, 지정 점의 자유 공간 전계를 돌려줍니다. 면 범함수를 사면체 한 겹의 체적 적분(일관 플럭스)으로 계산하므로 한쪽 curl을 취하지 않습니다. `solve_edge_current_3d`는 메시 모서리를 따른 필라멘트 전류로 (포트 없는) `maxwell3d` 연산자를 구동합니다. 일반 원천 모형이 아닌 검증용 구동입니다. 측정 전에 등록한 기준 중 0.2 파장 쌍극자·정사각 고리 대 닫힌 꼴(λ/30에서 패턴 오차 9.6e-4, 1.7e-3, 차수 1.98), 면 불변성, 1 m·3 m 전계, 유전 손실이 있는 에너지 수지(2.3e-2)는 충족했고, 입력 전력의 경계 거리 기준 B1은 등록했으나 미충족입니다(0.0435 > 0.0370). 흡수 경계는 바꾸지 않았습니다. [3D 방사장](packages/galerkin/radiation3d.md).
