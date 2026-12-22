# Added

## English

- `physmat`: **registry quantities for 3D frames.** New entries:
  - section dimensions: `width`, `height`, `tube_outer_radius`, `tube_inner_radius`, `flange_width`, `flange_thickness`, `web_thickness`;
  - `torsion_constant` and `line_force_density`;
  - section and nodal outputs: `shear_force`, `reaction_moment`, `applied_moment`, `normal_stress`;
  - mode outputs: `mode_displacement`, `mode_rotation`, `modal_mass`, `buckling_rotation`, `torsion_energy_fraction`.

  `moment` gains an `api` place, so nodal moments can be input. No existing quantity changes unit, menu or meaning.

## 한국어

- `physmat`: **3D 골조를 위한 등록부 물리량.** 새 항목:
  - 단면 치수: `width`, `height`, `tube_outer_radius`, `tube_inner_radius`, `flange_width`, `flange_thickness`, `web_thickness`;
  - `torsion_constant`와 `line_force_density`;
  - 단면·절점 출력: `shear_force`, `reaction_moment`, `applied_moment`, `normal_stress`;
  - 모드 출력: `mode_displacement`, `mode_rotation`, `modal_mass`, `buckling_rotation`, `torsion_energy_fraction`.

  `moment`에 `api` 자리가 더해져 절점 모멘트를 입력할 수 있습니다. 기존 물리량의 단위·메뉴·뜻은 바뀌지 않습니다.
