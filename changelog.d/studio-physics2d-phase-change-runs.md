# Added

## English

- Studio: the 2D physics routes (`/api/physics2d/check` and `/api/physics2d/run`) run `thermal.phase_change2d` on a rectangle through `simcase.phase_change2d_mesh` and `simcase.solve_phase_change2d`, equal to `simcase.run` bit for bit: a record of the temperature, the liquid fraction and the heat flux at up to 101 instants, each side's heat rates at the step that ends at the instant, the stored, latent and sensible heat, the melted area and length, the melt front named as the liquid fraction at 0.5, and the solve time as a range; a record over 8 MB is refused before the solve. [Phase change](docs/packages/simcase/thermal_phase_change2d.md).

## 한국어

- Studio: 2D 물리 경로(`/api/physics2d/check`와 `/api/physics2d/run`)가 직사각형의 `thermal.phase_change2d`를 `simcase.phase_change2d_mesh`와 `simcase.solve_phase_change2d`로 `simcase.run`과 비트 단위로 같게 실행합니다. 기록에는 순간 101개까지의 온도, 액상 분율, 열유속, 그 순간에 끝나는 걸음의 변마다 열량, 저장열·잠열·현열, 녹은 넓이와 길이, 액상 분율 0.5로 이름 붙인 녹음 앞면, 범위로 준 풀이 시간이 있습니다. 8 MB를 넘는 기록은 풀기 전에 거부합니다. [상변화](packages/simcase/thermal_phase_change2d.md).
