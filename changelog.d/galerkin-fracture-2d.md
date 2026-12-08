# Added

## English

- `galerkin`: **crack-tip J-integral and stress intensity factors in 2D.** `galerkin.fracture.crack_tip_integrals` post-processes a `solve_elasticity` result on a mesh whose crack is a notch: the J-integral (equivalent domain integral) and K_I, K_II (interaction integral with the Williams fields) on one or more annuli, with the energy release rate (K_I^2 + K_II^2)/E'. It refuses an annulus that reaches a boundary other than the crack faces, a material inside r_out other than the given E, nu and plane (a thermal strain included), and a body force or crack-face traction there; a slit with coincident nodes is refused by the 2D mesh check, so the crack is given as a notch. physmat registers crack_direction, integration_annulus_radii, j_integral, opening_stress_intensity_factor, sliding_stress_intensity_factor and energy_release_rate. [Fracture](docs/packages/galerkin/fracture2d.md).

## 한국어

- `galerkin`: **2D 균열 끝 J 적분과 응력 확대 계수.** `galerkin.fracture.crack_tip_integrals`는 균열을 노치로 준 메시의 `solve_elasticity` 결과를 후처리합니다. 고리 하나 이상에서 J 적분(등가 영역 적분)과 K_I, K_II(Williams 장과의 상호 적분), 에너지 해방률 (K_I^2 + K_II^2)/E'를 냅니다. 고리가 균열면이 아닌 경계에 닿거나, r_out 안 물성이 주어진 E, nu, 평면 상태와 다르거나(열변형 포함), 그곳에 체적력이나 균열면 견인력이 있으면 거부합니다. 겹친 절점의 슬릿은 2D 메시 검사가 거부하므로 균열은 노치로 줍니다. physmat에 crack_direction, integration_annulus_radii, j_integral, opening_stress_intensity_factor, sliding_stress_intensity_factor, energy_release_rate를 등록합니다. [파괴](packages/galerkin/fracture2d.md).
