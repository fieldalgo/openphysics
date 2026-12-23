# Fixed

## English

- `galerkin`: **explicit contact, review fixes.**
  - A face placed exactly on a rotated rigid plane is no longer refused as initially penetrating: gaps of rounding size (down to −64 eps times the size of the coordinates) count as contact. A real penetration is still refused, and the message states its depth.
  - A `RigidSphere3D` whose radius is below twice the largest edge of its contact faces is now checked against the faces as well as the nodes, so it can no longer enter the body between the nodes with no force (its force on such coarse faces is not accurate).
  - `ContactStepWarning` names a `contact_penalty_factor` above 100 (the step cap shrinks the step by about √κ) and a surface that moves farther in one step than the shortest edge of its contact faces.
  - The result docstring states the energy balance with its contact, surface-work and friction terms, and says that `impulse` holds the contact impulse and leaves out damping.
  - The κ advice says to compare support reactions, not the chattering instantaneous contact force.
  - The contact example's printed line is the one it prints under the default step cap, and its test now checks this.

  [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md#surfaces-and-contact).

## 한국어

- `galerkin`: **양해법 접촉, 검토 수정.**
  - 회전한 강체 평면 위에 정확히 놓은 면을 더 이상 시작 침투로 거부하지 않습니다: 반올림 크기의 틈(좌표 크기의 −64 eps배까지)은 접촉으로 셉니다. 실제 침투는 여전히 거부하며, 메시지가 그 깊이를 알려 줍니다.
  - 반지름이 접촉 면의 가장 긴 변의 두 배보다 작은 `RigidSphere3D`는 이제 절점과 함께 면에 대해서도 확인하므로, 더 이상 절점 사이로 힘 없이 몸 안에 들어가지 않습니다(그런 성긴 면에서 힘은 정확하지 않습니다).
  - `ContactStepWarning`은 100을 넘는 `contact_penalty_factor`(간격 상한이 간격을 약 √κ배 줄임)와, 한 단계에 접촉 면의 가장 짧은 변보다 멀리 움직이는 면을 알려 줍니다.
  - 결과 docstring은 접촉, 면의 일, 마찰 항이 있는 에너지 수지를 적고, `impulse`가 접촉 충격량을 포함하고 감쇠를 뺀다고 밝힙니다.
  - κ 조언은 들락거리는 순간 접촉력 대신 지지 반력을 비교하라고 합니다.
  - 접촉 예제의 출력 줄은 기본 간격 상한에서 실제로 출력하는 줄이며, 그 시험이 이를 확인합니다.

  [양해법 동역학](packages/galerkin/explicit_dynamics3d.md#면과-접촉).
