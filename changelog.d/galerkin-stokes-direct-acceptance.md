# Fixed

## English

- `galerkin.stokes`, `galerkin.stokes3d`: **the direct solve refuses a velocity that does not conserve mass.** With a very large viscosity over the mesh size (from about 1e13 Pa s/m in 2D and 1e14 in 3D, for example 1e21 Pa s over 1000 km) `solve_stokes` and `solve_stokes_3d` returned wrong velocities without an error, by factors at 1e15. The acceptance test compared both equations with one scale, which the momentum terms set. Momentum and continuity are now each judged to 1e-10 of their own terms, and the error says how to rescale the input. 2D `solve_navier_stokes` and `solve_non_newtonian_flow` share the check. Accepted answers are bit-identical. In very thin domains (length over gap from about 1e4) a wrong velocity can still pass. [Limits](docs/packages/galerkin/stokes.md#limits).

## 한국어

- `galerkin.stokes`, `galerkin.stokes3d`: **직접 풀이가 질량을 보존하지 않는 속도를 거부합니다.** 점성을 메시 크기로 나눈 값이 아주 크면(2D 약 1e13 Pa s/m, 3D 약 1e14부터. 예: 1000 km에 1e21 Pa s) `solve_stokes`와 `solve_stokes_3d`가 틀린 속도를 오류 없이 돌려줬고, 1e15에서는 몇십 배까지 틀렸습니다. 받아들임 검사가 두 식을 운동량 항이 정한 한 척도로 비교했기 때문입니다. 이제 운동량과 연속 식을 각각 자기 항 크기의 1e-10으로 판정하고, 오류가 입력의 척도를 바꾸는 법을 알려 줍니다. 2D `solve_navier_stokes`와 `solve_non_newtonian_flow`도 이 검사를 함께 씁니다. 받아들인 답은 비트까지 같습니다. 아주 얇은 영역(길이가 틈의 약 1e4배 이상)에서는 틀린 속도가 여전히 통과할 수 있습니다. [한계](packages/galerkin/stokes.md#한계).
