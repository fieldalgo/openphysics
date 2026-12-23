# Added

## English

- `galerkin`: **Bulk viscosity in explicit dynamics, for shocks.** `solve_explicit_dynamics_3d(artificial_viscosity=ArtificialViscosity())` adds the von Neumann-Richtmyer quadratic term with a linear term (defaults 0.06 and 1.2) in compression, cuts the step by the damping of the highest mode, and books the viscous work in the new result `viscous_dissipated_energy`. Off by default; runs without it are bit-identical. New registry quantities `linear_bulk_viscosity_coefficient`, `quadratic_bulk_viscosity_coefficient`, `viscous_dissipated_energy`. Registered before the code:
  - behind a 400 m/s shock the plastic strain error on 100, 200, 400 cells is +13.4, +5.8, +3.44 % against +29.7, +17.0, +10.1 % without; at 1,000 m/s +13.1 % against +175 %;
  - a ramped load is closer with it (+2.16 % against +4.76 %); energy balances ≤ 2.8e-4; the step estimate is 0.439 of the true step; a step costs up to 1.25 times as much.

  **Registered, not met:**
  - BV2: +3.44 % on 400 cells against 3 %;
  - BV3: the front is 7 cells wide against 3 to 5;
  - BV4: a smooth elastic pulse keeps 0.829 of its peak over ten wavelengths against 0.99; without the option the scheme keeps 0.905, so the bound was a fault of the case. Use it for shocks, not to carry waves.

  [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md#bulk-viscosity).

## 한국어

- `galerkin`: **양해법 동역학의 체적 점성, 충격파용.** `solve_explicit_dynamics_3d(artificial_viscosity=ArtificialViscosity())`는 압축에서 von Neumann-Richtmyer 2차 항에 선형 항을 더하고(기본 0.06과 1.2), 최고 모드의 감쇠로 간격을 줄이며, 점성 일을 새 결과 `viscous_dissipated_energy`에 적습니다. 기본으로 꺼져 있으며, 끈 실행은 비트 단위로 같습니다. 새 레지스트리 양 `linear_bulk_viscosity_coefficient`, `quadratic_bulk_viscosity_coefficient`, `viscous_dissipated_energy`. 코드 전에 등록:
  - 400 m/s 충격파 뒤 소성 변형률 오차는 100, 200, 400 셀에서 +13.4, +5.8, +3.44 %이며 이것 없이 +29.7, +17.0, +10.1 %; 1,000 m/s에서 +13.1 % 대 +175 %;
  - 경사 하중은 켜면 더 가깝습니다(+2.16 % 대 +4.76 %); 에너지 수지 ≤ 2.8e-4; 간격 추정은 참 간격의 0.439; 한 단계 비용은 최대 1.25배.

  **등록, 미충족:**
  - BV2: 400 셀에서 3 % 대비 +3.44 %;
  - BV3: 전선 폭 7 셀, 기준 3–5 셀;
  - BV4: 매끄러운 탄성 펄스가 열 파장을 지나 첨두의 0.829를 지킴, 기준 0.99; 옵션 없이도 기법은 0.905를 지키므로 기준은 사례의 결함이었습니다. 충격파에 쓰고 파동 전달에는 쓰지 마십시오.

  [양해법 동역학](packages/galerkin/explicit_dynamics3d.md#체적-점성).
