# Added

## English

- `galerkin`: **viscous and thermal losses of narrow tubes and slits in 3D acoustics.** `NarrowDuct` (a circular tube of `radius` or a slit of `gap`, with the gas's viscosity, thermal conductivity, specific heat and temperature) gives the low-reduced-frequency equivalent fluid of Zwikker–Kosten and Stinson, a complex density and bulk modulus (`effective_fluid`). `solve_acoustic_pressure_3d(..., narrow_regions={region: NarrowDuct})` puts it in mesh regions, for the vents and gaps of MEMS microphones and small loudspeakers. `narrow_regions=None` leaves the solve unchanged bit for bit. Registered before the code:
  - the closed forms match a numerical cross-section solve to 1.8e-10;
  - they reach the Hagen–Poiseuille, isothermal and Kirchhoff limits;
  - the finite-element field matches exact 1D solutions of the same fluid to 4.2e-6 (P2), and a two-region duct to 1.5e-9.

  **Registered, not met:** the convergence orders on ducts meshed with a single cell across: P2 2.14–2.17 (target 2.8), P1 0.85–1.13 (target 1.8). The lossless solve shows the same orders on those meshes; refined in all three directions, P2 reaches 2.87 (post hoc). Refused with `pml` and `solver="gmres"`. [3D acoustics](docs/packages/galerkin/acoustics3d.md#narrow-tubes-and-slits-viscous-and-thermal-losses).

## 한국어

- `galerkin`: **3D 음향에 좁은 관과 틈의 점성·열 손실이 생겼습니다.** `NarrowDuct`(반지름 `radius`의 원관 또는 폭 `gap`의 틈, 기체의 점성·열전도율·비열·온도)는 Zwikker–Kosten·Stinson의 낮은 환산 진동수 등가 유체, 즉 복소 밀도와 체적 탄성률(`effective_fluid`)을 줍니다. `solve_acoustic_pressure_3d(..., narrow_regions={영역: NarrowDuct})`는 이를 메시 영역에 넣어 MEMS 마이크와 소형 스피커의 통기구·틈을 다룹니다. `narrow_regions=None`이면 풀이가 비트까지 그대로입니다. 코드보다 먼저 등록한 기준대로:
  - 닫힌 꼴은 수치 단면 풀이와 1.8e-10 안에서 일치합니다;
  - Hagen–Poiseuille, 등온, Kirchhoff 극한에 닿습니다;
  - 유한요소 해는 같은 유체의 정확한 1D 해와 4.2e-6(P2), 두 영역 관과 1.5e-9 안에서 일치합니다.

  **등록, 미충족:** 단면을 한 칸으로 메시한 관에서의 수렴 차수입니다: P2 2.14–2.17(목표 2.8), P1 0.85–1.13(목표 1.8). 무손실 풀이도 그 메시에서 같은 차수를 보이며, 세 방향으로 세분하면 P2가 2.87에 이릅니다(사후 분석). `pml`, `solver="gmres"`와 함께 쓰면 거부합니다. [3D 음향](packages/galerkin/acoustics3d.md#좁은-관과-틈-점성열-손실).
