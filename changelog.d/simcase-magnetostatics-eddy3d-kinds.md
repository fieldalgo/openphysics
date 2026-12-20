# Added

## English

- `simcase`: **`em.magnetostatics3d` and `em.eddy_current3d`, 3D magnetic fields of a 3D component.** Both types solve on lowest-order Nédélec tetrahedra on the mesh of `thermal.steady3d`. Their ports are stranded solenoid coils, as in `em.induction_heating3d` and now shared with it through `simcase.coils3d`, and solid `conductors` driven between two terminal boundaries on `flux_walls`.
  - `em.magnetostatics3d` takes linear materials, a nonlinear `materials.<m>.bh_model` (`frohlich`, or a `table` of B and H) on a document with one port, or a linear permanent magnet (`remanent_flux_density`). It gives B, H, the magnetic energy (and coenergy), every port's flux linkage and, for linear documents, the inductance matrix.
  - `em.eddy_current3d` gives σE, B, the loss density, the loss by region and the port impedance R − iωL at one `frequency`.
  - Against closed forms on the finest of three meshes:
    - solenoid inductance within 8.8e-3;
    - coaxial-line inductance within 2.2e-3;
    - a saturated Frohlich rod's flux density within 4.0e-3;
    - a permanent-magnet rod within 2.7e-3;
    - the induced loss and the coil resistance within 6.1e-3 and 5.4e-3, and its inductance within 8.3e-3 and 9.9e-3 (skin depth equal to and half the rod radius).

  `simcase.solve_magnetic3d` solves on an existing mesh. [3D magnetostatics and eddy currents](docs/packages/simcase/em_magnetic3d.md).

## 한국어

- `simcase`: **`em.magnetostatics3d`와 `em.eddy_current3d`, 3D 구성 요소의 3D 자기장.** 두 형식 모두 `thermal.steady3d`의 메시에서 최저차 Nédélec 사면체로 풉니다. 포트는 다발 솔레노이드 코일과 고체 `conductors`입니다. 코일은 `em.induction_heating3d`와 같으며 이제 `simcase.coils3d`로 함께 씁니다. 고체 도체는 `flux_walls` 위의 단자 경계 두 개 사이로 구동합니다.
  - `em.magnetostatics3d`는 선형 재료, 포트가 하나인 문서의 비선형 `materials.<m>.bh_model`(`frohlich`, 또는 B와 H의 `table`), 선형 영구 자석(`remanent_flux_density`)을 받습니다. B, H, 자기 에너지(와 공에너지), 포트마다의 쇄교 자속을 주고, 선형 문서는 인덕턴스 행렬도 줍니다.
  - `em.eddy_current3d`는 `frequency` 하나에서 σE, B, 손실 밀도, 영역별 손실, 포트 임피던스 R − iωL을 줍니다.
  - 세 메시 중 가장 고운 메시에서 닫힌 꼴과의 차이:
    - 솔레노이드 인덕턴스 8.8e-3 이내;
    - 동축 선로 인덕턴스 2.2e-3 이내;
    - 포화한 Frohlich 막대의 자속 밀도 4.0e-3 이내;
    - 영구 자석 막대 2.7e-3 이내;
    - 유도 손실과 코일 저항 6.1e-3, 5.4e-3 이내, 인덕턴스 8.3e-3, 9.9e-3 이내(표피 깊이가 막대 반지름과 같을 때와 절반일 때).

  `simcase.solve_magnetic3d`는 있는 메시에서 풉니다. [3D 정자기와 와전류](packages/simcase/em_magnetic3d.md).
