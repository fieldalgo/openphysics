# Changed

## English

- Tests: S6's cost check of `mechanics.phase_field_fracture3d` no longer asserts the measured time per staggered
  iteration against the estimate (registered within a factor 3; a slower run measured 3.5 times), which depends on
  the machine. It asserts the counts the estimate rests on: the tetrahedra, the free displacement unknowns, the
  solver, the table's time at those counts and the staggered iterations of a step below a crack's onset; the measured
  ratio is printed and stays a recorded measurement on the page.
  [3D phase-field fracture documents](docs/packages/simcase/mechanics_phase_field_fracture3d.md#validation).

## 한국어

- 시험: `mechanics.phase_field_fracture3d`의 S6 비용 확인이 기계에 따라 달라지는, 추정 대비 엇갈림 반복당 측정 시간(등록 기준 3배
  이내; 더 느린 실행에서 3.5배)을 더 이상 단언하지 않습니다. 추정이 기대는 개수, 곧 사면체, 자유 변위 미지수, 솔버, 그 개수에서의 표
  시간, 균열 개시 전 단계의 엇갈림 반복을 단언하며, 잰 비율은 출력하고 문서에 기록한 측정으로 남습니다.
  [3D 상장 파괴 문서](packages/simcase/mechanics_phase_field_fracture3d.md#검증).
