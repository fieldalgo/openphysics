# Changed

## English

- `simcase`: **`flow.compressible2d` judges a steady run by its last tenth and says whether it has settled**, after a first document review (a converging duct written from the page alone):
  - a misuse count that last grew at or before 0.9 × `end_time` in a single study is the new information `I-STARTUP-MISUSE`, with the time of its last growth, and `run --strict` passes; a count that grew in the last tenth keeps its warning; every misuse warning gives the time of its last growth (a correct duct had warned `W-INFLOW-CLIPPED` and `W-OUTFLOW-BACKFLOW` for its start-up);
  - a single study in which no inflow is possible (every subsonic inflow's total pressure at or below the lowest outlet pressure, no supersonic inflow, at rest) is refused with `E-DOMAIN` at the total pressure, instead of running to `max_steps`; a transient one names the cause in `W-LOW-MACH`;
  - the new warning `W-NOT-STEADY` and `summary.steady_state`: the drift of each boundary's mass flow and force between the last two tenths, the domain's mass storage (each 1e-2) and the range inside the last tenth (2e-2, for a slow resonance);
  - the summary gives per boundary the mass flow and force over the judged window and the mean pressure and Mach number of the boundary cells.

  `galerkin.compressible_flow` records, without changing a step, `step_time`, `boundary_mass_flow_per_depth`, `boundary_force_per_depth` and `misuse_last_time_by_tag`; every earlier output is bitwise unchanged. **Registered, not met:** a closed shock tube ended before its reflections (case U3) was expected to warn through the force drift; it measured 6.8e-3 (limit 1e-2) and did not. A steady verdict now needs at least 10 acoustic transits of the domain (`W-NOT-STEADY` "not judged" below that, and `steady_state.signal_speed_ratio` from the engine's new `step_signal_speed`); **registered, not met** for that rule: a closed box sloshing at its eigenperiod 2 L/a, ended at 12 transits, passed, because the last tenth is shorter than one period. Then, after an independent review: the windows are max(T/10, 2 t_a) long (not judged when the two cover more than half of the run); each boundary's force is judged against its own pressure integral (the engine's new `boundary_pressure_integral_per_depth`) and its range per component, each open boundary's mass flow against its own mean with a floor of 1e-6 ρ0 c0 times the open length; a domain with nothing to measure is not judged; `--strict` exits 3 on `W-NOT-STEADY`; the no-inflow refusal does not apply with a supersonic exit. [Page](docs/packages/simcase/compressible_flow2d.md).

## 한국어

- `simcase`: **`flow.compressible2d`가 정상 실행을 마지막 1/10로 판정하고 자리 잡았는지 알립니다.** 첫 문서 검토(페이지만 보고 쓴 수렴 덕트) 뒤의 고침입니다:
  - single 연구에서 마지막으로 늘어난 시각이 0.9 × `end_time` 이하인 오용 계수는 새 정보 `I-STARTUP-MISUSE`로 마지막 시각과 함께 알리고, `run --strict`는 통과합니다. 마지막 1/10에 늘어난 계수는 경고로 남습니다. 오용 경고마다 마지막으로 늘어난 시각을 줍니다(올바른 덕트가 시작 과정 때문에 `W-INFLOW-CLIPPED`와 `W-OUTFLOW-BACKFLOW`를 냈었음);
  - 유입이 불가능한 single 연구(모든 아음속 유입의 전압이 가장 낮은 출구 압력 이하, 초음속 유입 없음, 정지)는 `max_steps`까지 돌지 않고 전압 경로에서 `E-DOMAIN`으로 거부합니다. transient 연구는 `W-LOW-MACH`가 원인을 말합니다;
  - 새 경고 `W-NOT-STEADY`와 `summary.steady_state`: 마지막 두 1/10 사이 경계별 질량 유량과 힘의 변화, 영역의 질량 축적(각 1e-2), 마지막 1/10 안의 범위(2e-2, 느린 공명);
  - 요약에 경계별로 판정 구간의 질량 유량과 힘, 경계 셀의 평균 압력과 마하수를 줍니다.

  `galerkin.compressible_flow`는 걸음을 바꾸지 않고 `step_time`, `boundary_mass_flow_per_depth`, `boundary_force_per_depth`, `misuse_last_time_by_tag`를 기록하며, 이전 출력은 모두 비트 단위로 같습니다. **등록, 미충족:** 반사 전에 끝낸 닫힌 충격관(U3)은 힘 변화로 경고할 것으로 예상했으나 6.8e-3(한도 1e-2)으로 경고하지 않았습니다. 이제 정상 판정에는 영역의 음향 통과 10번 이상이 필요합니다(그보다 짧으면 `W-NOT-STEADY` "not judged"; 엔진의 새 `step_signal_speed`로 `steady_state.signal_speed_ratio`). 이 규칙에 대해서도 **등록, 미충족**: 고유 주기 2 L/a로 출렁이는 닫힌 상자를 12번 통과에서 끝내면, 마지막 1/10이 한 주기보다 짧아 통과했습니다. 이어서 독립 검토 뒤: 구간 길이는 max(T/10, 2 t_a)이며(두 구간이 실행의 절반을 넘으면 판정하지 않음), 경계마다 힘은 자기 압력 적분(엔진의 새 `boundary_pressure_integral_per_depth`)으로, 범위는 성분마다, 열린 경계의 질량 유량은 자기 평균(바닥 1e-6 ρ0 c0 × 열린 길이)으로 판정합니다. 잴 것이 없는 영역은 판정하지 않고, `--strict`는 `W-NOT-STEADY`에서 3으로 끝나며, 초음속 출구가 있으면 유입 불가 거부를 적용하지 않습니다. [페이지](docs/locales/ko/pages/packages/simcase/compressible_flow2d.md).
