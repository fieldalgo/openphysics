# Added

## English

- `galerkin`: **contact with rigid surfaces in explicit dynamics.** `solve_explicit_dynamics_3d(contact=...)` presses the nodes of exterior faces against `RigidPlane3D` and `RigidSphere3D` surfaces that move by a prescribed displacement. It uses a node-to-surface penalty (`contact_penalty_factor`) and Coulomb friction with a stick spring. The stable step includes the penalty springs by Weyl's inequality, so a new contact never invalidates the step. The energy balance books the contact energy, the work of the moving surfaces and the friction dissipation; the dissipation is the work of the tangential forces. New registry quantities: `contact_energy`, `frictional_dissipated_energy`, `rigid_surface_work`, `contact_penalty_factor`, and `minimum_gap`. While contact is declared, the step is also capped so that the contact springs' omega_c dt stays at most `contact_step_limit` (default 0.5; `None` removes it): velocity Verlet makes energy each time a one-sided penalty spring opens or closes, steeply more at larger omega_c dt, and on a chattering unstructured face the cap reduces the energy error from 6.4e-2 to 3.8e-4 of the kinetic energy at 2 to 2.7 times the steps. New registry quantities `contact_step_limit` and `contact_step_product`. Registered before the code:
  - a bar thrown against a wall: contact time within 0.75 % of 2L/c, stress ρcV within 0.1 %, rebound within 0.7 %;
  - no tension at separation;
  - the step bound against the exact eigenvalues with the contact springs;
  - stick on an incline;
  - eight injected defects caught.

  **Registered, not met:**
  - K1-d and K1-e: the strain energy left after release is 1.3 % and the energy balance 4.7e-3, because the face nodes chatter at the penalty frequency;
  - K2-a: the Hertz force is 11 % high on the finest mesh; a static solve on the same mesh gives the same error, about half of which is the finite block and the rest the mesh;
  - K4, K5-b and K12, the rigid-block friction closed forms (off by 1.4–21 %): steady Coulomb sliding of the elastic block is dynamically unstable in this model; a linearised analysis gives its growth rate (the measures stated in advance did not confirm it; a measure completed after the first run agrees within 0.2 % on two cases and is confirmed on a third fixed beforehand), and the mean deceleration stays within 3 % of μg;
  - K6-a: a moving plane transmits a pulse 1.5 times less accurately than a prescribed velocity;
  - K7-b: the cube's contact opens too soon for the growth-rate fit; the bar's rate is within 0.2 % of the scheme's;
  - K11: cost.

  [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md#contact-with-rigid-surfaces).

## 한국어

- `galerkin`: **양해법 동역학에 강체 면과의 접촉이 생겼습니다.** `solve_explicit_dynamics_3d(contact=...)`는 외부 면의 절점을 지정 변위로 움직이는 `RigidPlane3D`, `RigidSphere3D` 면에 눌러 줍니다. 절점-면 벌칙(`contact_penalty_factor`)과 고착 스프링이 있는 Coulomb 마찰을 씁니다. 안정 간격은 Weyl 부등식으로 벌칙 스프링을 포함하므로, 새 접촉이 간격을 무효로 만들지 않습니다. 에너지 수지는 접촉 에너지, 움직이는 면이 한 일, 마찰 소산을 장부에 넣으며, 소산은 접선력이 한 일입니다. 새 레지스트리 양: `contact_energy`, `frictional_dissipated_energy`, `rigid_surface_work`, `contact_penalty_factor`, `minimum_gap`. 접촉을 선언하면 간격은 접촉 스프링의 omega_c dt가 `contact_step_limit`(기본값 0.5, `None`이면 없음)를 넘지 않도록 한 번 더 묶입니다. 한쪽으로만 작용하는 벌칙 스프링이 열리거나 닫힐 때마다 속도 Verlet은 에너지를 만들고 omega_c dt가 클수록 가파르게 더 만듭니다. 들락거리는 비정형 면에서 이 상한은 단계 수 2–2.7배로 에너지 오차를 운동 에너지의 6.4e-2에서 3.8e-4로 줄입니다. 새 레지스트리 양 `contact_step_limit`, `contact_step_product`. 코드보다 먼저 등록한 기준대로:
  - 벽에 던진 막대: 접촉 시간 2L/c의 0.75 % 안, 응력 ρcV의 0.1 % 안, 반발 0.7 % 안;
  - 떨어질 때 인장 없음;
  - 접촉 스프링이 있는 정확한 고유값 대비 간격 한계;
  - 경사면 고착;
  - 주입한 결함 여덟 개를 모두 잡습니다.

  **등록, 미충족:**
  - K1-d와 K1-e: 끝면 절점이 벌칙 진동수로 들락거려 떨어진 뒤 남는 변형 에너지가 1.3 %, 에너지 수지가 4.7e-3입니다;
  - K2-a: 가장 고운 메시에서 Hertz 힘이 11 % 큽니다. 같은 메시의 정적 풀이도 같은 오차를 주며, 그 약 절반은 유한 블록, 나머지는 메시에서 옵니다;
  - K4, K5-b, K12, 강체 블록 마찰의 닫힌 꼴(1.4–21 % 어긋남): 이 모델에서 탄성 블록의 정상 Coulomb 미끄럼은 동역학적으로 불안정하며, 선형화 해석이 성장률을 주며(미리 정한 척도들은 확인하지 못했고, 첫 실행 뒤에 완성한 척도는 두 사례에서 0.2 % 안에서 맞고 미리 정한 세 번째 사례에서 확인됩니다), 평균 감속도는 μg의 3 % 안에 머뭅니다;
  - K6-a: 움직이는 평면은 지정 속도보다 펄스를 1.5배 덜 정확하게 전달합니다;
  - K7-b: 정육면체는 접촉이 너무 일찍 열려 성장률을 맞출 수 없습니다. 막대의 성장률은 기법의 값과 0.2 % 안에서 맞습니다;
  - K11: 비용.

  [양해법 동역학](packages/galerkin/explicit_dynamics3d.md#강체-면과의-접촉).
