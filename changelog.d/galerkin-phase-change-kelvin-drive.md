# Fixed

## English

- `galerkin.phase_change`: **a small temperature difference at a Kelvin level is solved, or refused, never silently wrong**, in `solve_phase_change_heat` and `solve_phase_change_heat_regions`. Newton's target was measured against conduction and convection at the absolute temperature (about h × 300 K) while the drive is h ΔT. Below about 1e-4 K at 300 K a step met the target before it was solved, and the liquid fraction was off by 3e-2 to 4e-2 with the melted total right. The target is now measured against the terms as they drive the step, with the absolute terms only in a rounding floor (`galerkin._rounding_floor`, shared with the buoyant flow engines). The fraction then follows the resolution of the temperatures (5.8e-7 at 1e-6 K). A problem driven only by temperatures whose spread is below 1e-7 of their level is refused with that number. Ordinary cases are bit-identical; the paraffin-in-aluminium example moves by at most 1.3e-9 K. [Phase change](docs/packages/galerkin/phase_change.md).

## 한국어

- `galerkin.phase_change`: `solve_phase_change_heat`와 `solve_phase_change_heat_regions` 모두 **켈빈 수준의 작은 온도 차를 풀거나 거부하며, 조용히 틀리지 않습니다.** Newton의 목표를 절대 온도의 전도와 대류(대략 h × 300 K)에 견주었는데, 움직이는 힘은 h ΔT입니다. 300 K에서 대략 1e-4 K 아래이면 단계가 풀리기 전에 목표를 맞췄고, 녹은 총량은 맞은 채 액상 분율이 3e-2–4e-2 틀렸습니다. 이제 목표는 단계를 움직이는 항에 견주고, 절대 항은 반올림 하한(부력 유동 엔진과 같은 `galerkin._rounding_floor`)에만 씁니다. 분율은 온도의 분해능을 따릅니다(1e-6 K에서 5.8e-7). 온도만으로 움직이며 그 퍼짐이 수준의 1e-7보다 작은 문제는 그 값을 알리며 거부합니다. 보통의 경우는 비트 단위로 같고, 알루미늄 속 파라핀 예제는 최대 1.3e-9 K 움직입니다. [상변화](packages/galerkin/phase_change.md).
