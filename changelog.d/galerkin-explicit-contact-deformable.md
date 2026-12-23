# Added

## English

- `galerkin`: **contact between deformable bodies in explicit dynamics.** `solve_explicit_dynamics_3d(contact={("tag_a", "tag_b"): SurfacePair3D(friction_coefficient=...)})` presses two exterior face tags of the mesh against each other, beside the rigid surfaces. Two-pass penalty node-to-face contact at half weight per pass (so the order of the declaration does not change a bit), with tributary-area springs, pseudo-normals at edges and vertices, Coulomb friction on the relative slip, thin-body rules and a named stop when bodies pass through each other. A uniform-grid search with a skin serves several steps and gives the same pairs, to the bit, as a search every step. The pair springs' Gershgorin frequency is computed every step and cuts the step when it grows (new result `contact_frequency`). A rigid sphere smaller than its faces is now also checked against the faces. A formed pair that slides past the other face's rim keeps that face's plane distance up to one reference length, then is released with its energy booked (`PairReleaseWarning`). A curved contact patch with fewer than 20 formed nodes at its largest force raises `ContactResolutionWarning` (rigid surfaces) or `PairResolutionWarning` (pairs) once: such a patch is far stiffer than the continuum. In `simcase`, `W-CONTACT-RESOLUTION` now carries that warning at the surface the engine names, and `W-CONTACT-SPHERE-SIZE` says that a small sphere's force is too large, not too small. Registered before the code, with an amendment from an independent review:
  - two bars colliding: contact time within 0.36 % of 2L/c, interface stress within 0.07 % of ρcV/2, velocities exchanged within 0.6 %;
  - momentum to rounding, frictionless angular momentum to rounding, and with friction within the derived residual;
  - friction between blocks: dissipation within 0.33 %, deceleration within 0.25 %;
  - the patch test exact to 1e-7 on matching meshes;
  - a thin plate is neither crossed nor grabbed from its far side;
  - one step at 9e4 tetrahedra with 1e4 pair triangles takes 1.7 times a step without the pair.

  **Registered, not met:**
  - D4: the patch test on 4 × 4 over 6 × 6 cells, stress 6.39 % against 6 % (a stated limit of the method);
  - D8: a sphere smaller than the faces gets a force (it no longer enters between the nodes), but 2,693 N against 913 N on a resolved mesh;
  - D11: two of seven injected defects are not caught;
  - D2: Hertz impact of two elastic spheres, peak force 21 % high and contact time 18 % short on the finest mesh, halved from the coarser ones (the near field is likely under-resolved); its runs exceed their time budget;
  - D13: the patch test takes 68 s against 30 s.

  [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md#contact-between-deformable-bodies).

## 한국어

- `galerkin`: **양해법 동역학에 변형체 사이의 접촉이 생겼습니다.** `solve_explicit_dynamics_3d(contact={("tag_a", "tag_b"): SurfacePair3D(friction_coefficient=...)})`는 강체 면과 함께 메시의 외부 면 태그 둘을 서로 누릅니다. 패스마다 절반 가중을 쓰는 두 패스 벌칙 절점-면 접촉이므로 선언 순서는 비트 하나 바꾸지 않습니다. 분담 면적 스프링, 모서리와 꼭짓점의 의사 법선, 상대 미끄럼에 대한 Coulomb 마찰, 얇은 물체 규칙, 물체가 서로를 통과할 때 이름 밝힌 멈춤을 씁니다. 피부를 둔 균일 격자 검색이 여러 단계를 맡으며 매 단계 검색과 비트 단위로 같은 짝을 줍니다. 짝 스프링의 Gershgorin 진동수를 매 단계 세어 커지면 간격을 자릅니다(새 결과 `contact_frequency`). 면보다 작은 강체 구는 이제 면에 대해서도 확인합니다. 상대 면의 가장자리를 지나 미끄러지는 형성된 짝은 기준 길이 하나까지 그 면의 평면 거리를 유지한 뒤 에너지를 수지에 넣고 풀립니다(`PairReleaseWarning`). 최대 힘에서 형성된 절점이 20개보다 적은 곡면 접촉부는 `ContactResolutionWarning`(강체 면) 또는 `PairResolutionWarning`(짝)을 한 번 냅니다: 그런 접촉부는 연속체보다 훨씬 뻣뻣합니다. `simcase`에서 `W-CONTACT-RESOLUTION`은 이제 엔진이 지정한 면에 그 경고를 싣고, `W-CONTACT-SPHERE-SIZE`는 작은 구의 힘이 작은 것이 아니라 너무 크다고 말합니다. 코드보다 먼저 등록하고 독립 검토의 수정을 더한 기준대로:
  - 충돌하는 막대 둘: 접촉 시간이 2L/c의 0.36 % 안, 경계면 응력이 ρcV/2의 0.07 % 안, 속도 교환이 0.6 % 안;
  - 운동량이 반올림까지, 마찰 없는 각운동량이 반올림까지, 마찰이 있으면 유도한 잔차 안;
  - 블록 사이 마찰: 소산이 0.33 % 안, 감속도가 0.25 % 안;
  - 맞는 메시의 패치 시험이 1e-7까지 정확;
  - 얇은 판은 뚫리지도 반대편에서 잡히지도 않습니다;
  - 1e4 짝 삼각형을 가진 9e4 사면체에서 한 단계가 짝 없는 단계의 1.7배.

  **등록, 미충족:**
  - D4: 6 × 6 위 4 × 4 셀의 패치 시험, 6 % 기준에 응력 6.39 %(방법의 밝힌 한계);
  - D8: 면보다 작은 구는 힘을 받지만(더 이상 절점 사이로 들어가지 않음), 분해된 메시의 913 N 대비 2,693 N;
  - D11: 주입한 결함 일곱 중 둘을 잡지 못합니다;
  - D2: 탄성 구 둘의 Hertz 충돌, 가장 고운 메시에서 최대 힘이 21 % 크고 접촉 시간이 18 % 짧으며 성긴 메시들보다 절반으로 줄었음(근접장이 덜 분해되었을 가능성); 그 실행은 시간 예산을 넘습니다;
  - D13: 패치 시험이 30 s 기준에 68 s.

  [양해법 동역학](packages/galerkin/explicit_dynamics3d.md#변형체-사이의-접촉).
