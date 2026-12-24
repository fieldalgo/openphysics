# Added

## English

- `simcase`: **electroquasistatics documents in 2D, `em.transient_electroquasistatic2d` and `em.electroquasistatic2d`**, planar and axisymmetric. After voltages are applied, the first gives the potential, the charge that gathers where materials meet, the charge each conductor delivers, conduction currents, loss and energy at every instant. The second gives currents, loss, impedance with parallel R and C and tan δ, and on request the conductance and capacitance matrices, at one or more frequencies. `W-CHARGE-REVERSAL` names a step that reverses a relaxing charge, and `W-QUASISTATIC` a size and frequency at which the missing magnetic induction or wave propagation matters. Two examples, `em_charging_two_layer_insulation` and `em_lossy_bead_axisymmetric`. [2D electroquasistatics documents](docs/packages/simcase/em_electroquasistatic2d.md).
- `simcase`: **electroquasistatics documents in 3D, `em.transient_electroquasistatic3d` and `em.electroquasistatic3d`**, with the inputs, results and warnings of the 2D ones on the meshes and conductors of `em.electrostatics3d`, up to 75,000 nodes. Two examples, `em_charging_layered_plate3d` and `em_electrode_pair3d`. [3D electroquasistatics documents](docs/packages/simcase/em_electroquasistatic3d.md).
- `physmat`: result names for them: `admittance_per_depth`, `region_joule_power`, `interface_free_charge`, `interface_positive_free_charge`, `interface_negative_free_charge` (each also `_per_depth`), `minimum_electric_potential` and `maximum_electric_potential`.

## 한국어

- `simcase`: **2D 준정전 문서 `em.transient_electroquasistatic2d`와 `em.electroquasistatic2d`**, 평면과 축대칭. 앞의 것은 전압을 건 뒤 시각마다 전위, 재료가 만나는 곳에 모이는 전하, 도체마다 나른 전하, 전도 전류, 손실, 에너지를 냅니다. 뒤의 것은 주파수마다 전류, 손실, 임피던스와 병렬 R·C와 tan δ를, 청하면 컨덕턴스·정전용량 행렬을 냅니다. `W-CHARGE-REVERSAL`은 이완하는 전하를 뒤집는 걸음을, `W-QUASISTATIC`은 빠진 자기 유도나 파동 전파가 영향을 주는 크기와 주파수를 알립니다. 예제는 `em_charging_two_layer_insulation`과 `em_lossy_bead_axisymmetric`입니다. [2D 준정전 문서](packages/simcase/em_electroquasistatic2d.md).
- `simcase`: **3D 준정전 문서 `em.transient_electroquasistatic3d`와 `em.electroquasistatic3d`**. 입력, 결과, 경고는 2D와 같고 메시와 도체는 `em.electrostatics3d`와 같으며 절점 75,000개까지입니다. 예제는 `em_charging_layered_plate3d`와 `em_electrode_pair3d`입니다. [3D 준정전 문서](packages/simcase/em_electroquasistatic3d.md).
- `physmat`: 이 문서들의 결과 이름 `admittance_per_depth`, `region_joule_power`, `interface_free_charge`, `interface_positive_free_charge`, `interface_negative_free_charge`(`admittance_per_depth`를 뺀 넷은 `_per_depth`도), `minimum_electric_potential`, `maximum_electric_potential`.
