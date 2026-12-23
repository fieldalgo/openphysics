# Fixed

## English

- `galerkin.stokes`, `galerkin.stokes3d`, `galerkin.level_set`: **the direct flow solves do not depend on the units and hold in long thin domains.** The saddle-point system was factored without scaling. With a large viscosity over the mesh size, or a length of many gaps, mass conservation was lost to rounding: velocities were wrong without an error or, since the acceptance test was split, refused. `solve_two_phase_flow` was 1e-4 off with viscosities of 1e10 Pa s. The pressure is now scaled by a power of two that follows the matrix entries and the aspect ratio of the domain. From 1e-15 to 1e18 Pa s/m the velocity agrees within 3e-15, and channels as long as 1e12 gaps are solved with an error of about 3e-16 times the length over the gap. The direct solves of `solve_navier_stokes`, `solve_navier_stokes_3d`, their transient forms and `solve_non_newtonian_flow` share it. The factors are no larger than before, and five times smaller for a closed 64×64 cavity. Other results change at rounding level. [Units and thin domains](docs/packages/galerkin/stokes.md#units-and-thin-domains).

## 한국어

- `galerkin.stokes`, `galerkin.stokes3d`, `galerkin.level_set`: **유동의 직접 풀이가 단위에 좌우되지 않고 길고 얇은 영역에서도 맞습니다.** 안장점 계를 척도 없이 분해했기 때문에, 점성 나누기 메시 크기가 크거나 길이가 틈의 여러 배이면 질량 보존이 반올림에 묻혔습니다. 속도가 오류 없이 틀리거나, 받아들임 검사를 나눈 뒤로는 거부됐습니다. `solve_two_phase_flow`는 점도 1e10 Pa s에서 1e-4 틀렸습니다. 이제 행렬 성분과 영역의 가로세로비를 따르는 2의 거듭제곱으로 압력의 척도를 맞춥니다. 1e-15–1e18 Pa s/m에서 속도가 3e-15 안에서 같고, 틈의 1e12배까지 긴 채널을 길이/틈의 약 3e-16배 오차로 풉니다. `solve_navier_stokes`, `solve_navier_stokes_3d`, 그 과도 풀이, `solve_non_newtonian_flow`의 직접 해법도 함께 씁니다. 분해의 크기는 전보다 크지 않고, 닫힌 64×64 공동에서는 5분의 1입니다. 다른 결과는 반올림 수준에서 바뀝니다. [단위와 얇은 영역](packages/galerkin/stokes.md#단위와-얇은-영역).
