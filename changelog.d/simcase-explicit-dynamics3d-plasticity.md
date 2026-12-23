# Added

## English

- `simcase`: **J2 plasticity in 3D explicit dynamics documents.** `mechanics.explicit_dynamics3d` takes `model: {"type": "j2_plasticity", "hardening": "linear" | "voce" | "table", "nodal_volume"}` and runs the engine's finite-strain J2 plasticity. The values come from the materials, under the names `mechanics.plasticity3d` reads (`yield_stress`, `isotropic_hardening_modulus`), with `saturation_stress` and `saturation_rate` for Voce and `flow_stress_table` for the table. The body takes one law: regions of the body that give different values are refused, a region outside it is not compared.
  - Refused before the solve: a missing or non-positive yield stress, negative hardening, a table out of order or not starting at the yield stress, `c01_fraction` or `terms` with `j2_plasticity`, and a start beyond yield (the engine would return it at time[0], and the work of that return is not booked).
  - `W-EXPLICIT-PLASTIC-SHOCK`, before the solve: a velocity step (faster than 18 h_min/c_L, from a measured ramp ladder) above the Hugoniot elastic limit's particle velocity v_HEL = σ_HEL/(ρ c_L). The engine has no artificial viscosity, so the ringing behind a plastic shock is locked into the plastic strain.
  - Results: `equivalent_plastic_strain` and `pressure` per tetrahedron in `fields.npz`, `plastic_dissipated_energy_J` in `history.csv`, a `plasticity` block in the summary; the energy scale includes the plastic work. Elastic documents give the same bytes as before.
  - New example `explicit_taylor_bar.json`: the engine page's copper Taylor bar on 304 tetrahedra, about 4 s; its foot radius is not converged and it is not a validation (the engine page's P5 is). [3D explicit dynamics documents](docs/packages/simcase/mechanics_explicit3d.md#j2-plasticity-xp1xp9).
  - **Registered, not met:** XP9's aluminium cases (400 m/s and 150 m/s steps, the ramp and 0.9 v_HEL) were not run, because the review case's aluminium parameters are not in the engine's tests or page; post hoc checks on the example's copper stand in.

## 한국어

- `simcase`: **3D 양해법 동역학 문서의 J2 소성.** `mechanics.explicit_dynamics3d`가 `model: {"type": "j2_plasticity", "hardening": "linear" | "voce" | "table", "nodal_volume"}`를 받아 엔진의 유한 변형 J2 소성을 실행합니다. 값은 재료에서 오며, `mechanics.plasticity3d`가 읽는 이름(`yield_stress`, `isotropic_hardening_modulus`)에 Voce의 `saturation_stress`, `saturation_rate`와 표의 `flow_stress_table`을 씁니다. 물체는 법칙 하나를 받습니다. 물체의 영역이 다른 값을 주면 거부하고, 물체 밖의 영역은 비교하지 않습니다.
  - 풀기 전에 거부: 없거나 양수가 아닌 항복 응력, 음의 경화, 순서가 어긋나거나 항복 응력에서 시작하지 않는 표, `j2_plasticity`에 준 `c01_fraction`이나 `terms`, 항복을 넘는 시작(엔진이 time[0]에서 되돌리고 그 일은 장부에 들어가지 않음).
  - 풀기 전의 `W-EXPLICIT-PLASTIC-SHOCK`: 위고니오 탄성 한계의 입자 속도 v_HEL = σ_HEL/(ρ c_L)를 넘는 속도 계단(18 h_min/c_L보다 빠른 변화, 잰 경사 사다리에서). 엔진에 인공 점성이 없어 소성 충격파 뒤의 떨림이 소성 변형률에 고정됩니다.
  - 결과: `fields.npz`에 사면체마다 `equivalent_plastic_strain`과 `pressure`, `history.csv`에 `plastic_dissipated_energy_J`, 요약에 `plasticity` 블록; 에너지 척도에 소성 일이 들어갑니다. 탄성 문서는 전과 같은 바이트를 줍니다.
  - 새 예제 `explicit_taylor_bar.json`: 엔진 페이지의 구리 Taylor 막대를 사면체 304개로, 약 4 s; 발 반지름은 수렴하지 않았고 검증이 아닙니다(검증은 엔진 페이지의 P5). [3D 양해법 동역학 문서](packages/simcase/mechanics_explicit3d.md#j2-소성-xp1xp9).
  - **등록했으나 미충족:** XP9의 알루미늄 경우(400 m/s와 150 m/s 계단, 경사, 0.9 v_HEL)는 실행하지 않았습니다. 검토 사례의 알루미늄 매개변수가 엔진의 테스트나 페이지에 없기 때문입니다. 예제의 구리로 한 사후 검사가 대신합니다.
