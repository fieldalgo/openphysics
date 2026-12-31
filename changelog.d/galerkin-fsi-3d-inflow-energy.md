# Fixed

## English

- `galerkin.fsi3d_transient.solve_transient_fsi_3d` no longer raises a warning wrongly on correct inflow runs. Its energy check (W-FSI-ENERGY) left out the kinetic energy that the flow carries in through a face with a prescribed velocity: the loads' work (`load_power`, the reaction times the velocity) does not hold it, so a correct run with an inflow showed its inflow's kinetic energy as an excess that did not fall with the time step, and warned (0.54 to 0.65 of the loads' work on a plate under a channel at 1 m/s). The result gains `inflow_kinetic_flux` (W, ∫ ½ρ|u|² (u − w)·n over the faces with a prescribed velocity but the interface, w the mesh velocity), and the balance adds it; the outflow term uses u − w too. On that plate the excess is now at most 5.9e-4 from 0.01 to 1 m/s, with a plug-shaped inlet and with an inflow that reverses, and no such run warns. No other number changes: the arrays of the plug column, the plate under still fluid and the plate pushed by a traction are the same bit for bit. See [the energy check](docs/packages/galerkin/fsi3d_transient.md#the-energy-check).

## 한국어

- `galerkin.fsi3d_transient.solve_transient_fsi_3d`가 유입이 있는 맞는 실행에서 잘못 내던 경고를 더 이상 내지 않습니다. 에너지 검사(W-FSI-ENERGY)는 흐름이 처방 속도가 있는 면으로 나르고 들어오는 운동 에너지를 빼먹었습니다. 하중이 한 일(`load_power`, 반력 곱하기 속도)에는 그것이 들어 있지 않으므로, 유입이 있는 맞는 실행은 유입의 운동 에너지를 시간 간격을 줄여도 줄지 않는 초과량으로 보여 주며 경고했습니다(수로 아래 판에서 1 m/s일 때 하중 일의 0.54–0.65). 결과에 `inflow_kinetic_flux`(W, 경계면을 뺀 처방 속도 면의 ∫ ½ρ|u|² (u − w)·n, w는 격자 속도)가 생기고 수지가 이것을 더합니다. 유출 항도 u − w를 씁니다. 그 판에서 0.01–1 m/s, 평평한(플러그) 입구, 거꾸로 흐르는 유입까지 초과량은 이제 많아야 5.9e-4이고 그런 실행은 경고하지 않습니다. 다른 수는 바뀌지 않습니다. 플러그 기둥, 정지 유체 아래 판, 견인력으로 미는 판의 배열은 비트까지 같습니다. [에너지 검사](packages/galerkin/fsi3d_transient.md#에너지-검사)를 보십시오.
