# Changed

## English

- `galerkin`: `solve_phase_field_fracture_2d` over-relaxes the damage update by default
  (`staggered_scheme="over-relaxed"`) and stops at `damage_tolerance` 1e-5 instead of 1e-4. An over-relaxed move
  is kept only when it does not raise the energy, so the stationary point is that of alternate minimisation. On
  the stable cases measured the answer matches `staggered_scheme="alternate"` at the same tolerance. Just below a
  crack's onset (the edge-cracked plate at 0.96 of its Griffith load) the new default takes 935 staggered
  iterations against 1321 before, with the reaction 10 times closer to a tight reference (3.5e-4 against 3.2e-3).
  Where a step is unstable the two schemes can reach different branches. Results now carry `staggered_scheme` and
  the rejected over-relaxed moves of each step (`staggered_rejected_moves`). The documented validation gates keep
  the previous scheme and tolerance, so their numbers are unchanged; the `mechanics.phase_field_fracture2d`
  document kind takes the new default tolerance.
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md#staggered-scheme-and-tolerance).

## 한국어

- `galerkin`: `solve_phase_field_fracture_2d`가 기본으로 손상 갱신을 과완화하고(`staggered_scheme="over-relaxed"`),
  `damage_tolerance` 1e-4 대신 1e-5에서 멈춥니다. 과완화 이동은 에너지를 올리지 않을 때만 받아들이므로, 정류점은 교대
  최소화의 정류점입니다. 잰 안정 경우에서 답은 같은 허용오차의 `staggered_scheme="alternate"`와 같습니다. 균열 시작
  바로 아래(가장자리 균열 판, Griffith 하중의 0.96)에서 새 기본은 엇갈림 반복 935번을 쓰고(이전 1321번), 반력은 엄격한
  기준에 10배 가깝습니다(3.5e-4, 이전 3.2e-3). 불안정한 걸음에서는 두 방식이 다른 가지로 갈 수 있습니다. 결과에
  `staggered_scheme`과 걸음마다 거부된 과완화 이동 수(`staggered_rejected_moves`)가 들어갑니다. 문서의 검증 관문은
  이전 방식과 허용오차를 그대로 써서 숫자가 바뀌지 않습니다. `mechanics.phase_field_fracture2d` 문서 종류는 새 기본
  허용오차를 씁니다.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md#엇갈림-방식과-허용오차).
