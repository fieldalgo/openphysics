# Fixed

## English

- `galerkin`: **RANS–SA: the gradient-jump penalty of the velocity carries the density.** `solve_rans_spalart_allmaras_2d` weighted the penalty of u and v by the kinematic viscosity ν_eff alone. In the momentum equation the penalty was therefore weaker by the factor ρ, and the solution depended on ρ at a fixed ν. On the second flat-plate mesh, water (ρ = 998) converged to reversed near-wall flow, with c_f(0.97) 81 % low; air (ρ = 1.2) moved the velocity by 1.6 %. This affects development versions since the RANS wall-cell stabilization of 2026-12-21; no release contained the module. Results at ρ = 1 (nondimensionalized) are unaffected and bit-identical; dimensional results with ρ ≠ 1 from those versions should be run again. The weight is now ρ ν_eff. The solution is now independent of ρ and of the mass unit to the stopping tolerance (velocity 1.6e-8, ν̃ 7.8e-8). The registered 1e-8 is not met. Give lengths in metres: with coordinates in millimetres the flat plate does not converge (see Limits). [2D RANS](docs/packages/galerkin/rans.md#unit-invariance-2026-12-22).

## 한국어

- `galerkin`: **RANS–SA: 속도의 기울기 도약 벌칙에 밀도를 넣음.** `solve_rans_spalart_allmaras_2d`는 u와 v의 벌칙을 운동학 점성 ν_eff만으로 가중했습니다. 그래서 운동량 방정식에서 벌칙이 ρ배 약했고, 같은 ν에서도 해가 ρ에 따라 달라졌습니다. 평판의 두 번째 격자에서 물(ρ = 998)은 벽 옆 역류 해로 수렴했고 c_f(0.97)이 81 % 낮았습니다. 공기(ρ = 1.2)는 속도를 1.6 % 바꿨습니다. 2026-12-21 RANS 벽 셀 안정화 이후의 개발판이 해당하며, 이 모듈을 담은 출시판은 없습니다. ρ = 1(무차원화) 결과는 영향이 없고 비트까지 같습니다. 그 개발판에서 ρ ≠ 1로 낸 차원 결과는 다시 돌려야 합니다. 이제 가중은 ρ ν_eff입니다. 해는 이제 정지 허용오차 안에서 ρ와 질량 단위에 무관합니다(속도 1.6e-8, ν̃ 7.8e-8). 등록한 1e-8은 충족하지 못했습니다. 길이는 m로 주십시오. 좌표를 mm로 쓰면 평판이 수렴하지 않습니다(한계 참고). [2D RANS](packages/galerkin/rans.md#단위-불변2026-12-22).
