# Added

## English

- `galerkin`, `simcase`: **3D acoustic and eddy-current solves say when their cells are too large.** At 20 cells per wavelength a wave in a duct 15 wavelengths long came out with 37 % error in the complex pressure, and a rod with cells of 8 skin depths with 40 % too little loss, both in silence. `solve_acoustic_pressure_3d` estimates its error from one more right-hand side (`cell_error` of the result and of the summary) and warns above 10 %, also naming a nearby resonance; `solve_acoustic_modes_3d` warns when a frequency may be more than 5 % too high; `solve_eddy_current_3d` warns above half a skin depth. The documents report `W-WAVE-CELLS` and `W-SKIN-DEPTH`. No result changes. The cells of a driven guide are still not judged. [Rules and limits](docs/packages/galerkin/wave_cells.md).
- `galerkin`, `simcase`: **an absorbing face at the end of a guide is reported.** It is made for a wave in free space and sends back part of a guided one on any mesh, 0.48 to 0.08 of the amplitude in a guide 20 mm wide at 8 to 14 GHz. `em.driven3d` reports `W-ABSORBING-GUIDE`; end the guide with a port. [Rule](docs/packages/galerkin/wave_cells.md#an-absorbing-face-at-the-end-of-a-guide).
- `simcase`: `acoustics.pressure3d`, `acoustics.modes3d`, `em.driven3d`, `em.eddy_current3d`, `em.induction_heating3d` and `em.transient_eddy3d` take `accept` for these codes, and `em.transient_eddy3d` for `W-CURRENT-STEP`; `simcase run --strict` counts them.

## 한국어

- `galerkin`, `simcase`: **3차원 음향과 와전류 풀이가 셀이 너무 크면 알립니다.** 파장당 셀이 20개여도 길이가 15파장인 덕트의 복소 압력은 37 % 틀렸고, 셀이 표피 깊이의 8배인 막대의 손실은 40 % 작게 나왔는데 둘 다 말이 없었습니다. `solve_acoustic_pressure_3d`는 우변 하나를 더 풀어 오차를 추정하고(결과와 요약의 `cell_error`) 10 %를 넘으면 경고하며, 가까운 공진도 알려 줍니다. `solve_acoustic_modes_3d`는 진동수가 5 %보다 높을 수 있으면, `solve_eddy_current_3d`는 셀이 표피 깊이의 절반을 넘으면 경고합니다. 문서는 `W-WAVE-CELLS`와 `W-SKIN-DEPTH`를 냅니다. 결과는 바뀌지 않습니다. 구동한 도파관의 셀은 아직 판단하지 않습니다. [규칙과 한계](packages/galerkin/wave_cells.md).
- `galerkin`, `simcase`: **도파관 끝의 흡수면을 알립니다.** 흡수면은 자유 공간의 파동에 맞춘 것이어서 어떤 메시에서도 도파관 파동의 일부를 돌려보냅니다. 폭 20 mm 도파관에서 8~14 GHz에 진폭의 0.48~0.08입니다. `em.driven3d`가 `W-ABSORBING-GUIDE`를 냅니다. 도파관은 포트로 끝내십시오. [규칙](packages/galerkin/wave_cells.md#도파관-끝의-흡수면).
- `simcase`: `acoustics.pressure3d`, `acoustics.modes3d`, `em.driven3d`, `em.eddy_current3d`, `em.induction_heating3d`, `em.transient_eddy3d`가 이 코드들의 `accept`를 받고, `em.transient_eddy3d`는 `W-CURRENT-STEP`도 받습니다. `simcase run --strict`가 이를 셉니다.
