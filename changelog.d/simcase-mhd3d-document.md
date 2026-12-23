# Added

## English

- `simcase`: **A liquid-metal duct through the end of a magnet, in 3D, as a document.** `flow.mhd3d` (experimental) takes a box-shaped duct with a flow rate, thin conducting walls, electrodes and symmetry sides, in a uniform field or in a magnet's end that is free of curl and divergence. It makes its own grid from the Hartmann number, gives both ends the developed flow of the local field, and splits the pressure drop into its developed and its 3D part. Its registered comparison with an independent solver has not been judged yet. A quarter of a square duct fits up to a Hartmann number of about 200, a full one up to about 15; what does not fit is refused before the solve, with the ways out. Velocities near the walls are not grid-converged on the default grid, and the summary says so. Not covered: other shapes, electrodes on part of a side, field maps, heat, turbulence, Studio. Examples `mhd_magnet_exit3d` and `mhd_magnet_entry3d`. [3D liquid-metal duct](docs/packages/simcase/mhd3d.md).

## 한국어

- `simcase`: **자석의 끝을 지나는 액체금속 관로를 3D 문서로 풉니다.** `flow.mhd3d`(실험적)는 유량, 얇은 전도 벽, 전극, 대칭면을 가진 상자 모양 관로를 균일한 자기장이나 회전과 발산이 없는 자석 끝의 자기장에서 받습니다. Hartmann 수로 격자를 스스로 만들고, 양 끝에 국소 자기장의 완전 발달 유동을 주며, 압력 강하를 발달 몫과 3D 몫으로 나눕니다. 독립적인 해석기와 견주는 등록된 비교는 아직 판정하지 않았습니다. 정사각형 관로의 사분의 일은 Hartmann 수 약 200까지, 전체는 약 15까지 들어갑니다. 들어가지 않는 문서는 풀기 전에 거부하며 다른 방법을 알려 줍니다. 벽 근처의 속도는 기본 격자에서 수렴하지 않았고 요약에도 그렇게 나옵니다. 다른 모양, 면 일부의 전극, 자기장 지도, 열, 난류, Studio는 다루지 않습니다. 예제는 `mhd_magnet_exit3d`와 `mhd_magnet_entry3d`입니다. [3D 액체금속 관로](packages/simcase/mhd3d.md).
