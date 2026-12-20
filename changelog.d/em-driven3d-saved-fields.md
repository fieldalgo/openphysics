# Fixed

## English

- `simcase`: **`em.driven3d` runs with its default `results.save_fields` again.** The run passed each port's index as `driven_port`, while galerkin's `solve_time_harmonic_electric_field_3d` takes the port's face tag (a string), so every document that saved fields (the default) stopped with `TypeError` before any result. The run now passes each port's tag; the scattering matrix and the saved fields are those of the same solver calls. Its `summary.json` names the units of the saved arrays in `field_units`, as the other kinds do, in place of `electric_field_unit` and `electric_field_line_integral_unit`, which no run could write before. [em.driven3d](docs/packages/simcase/em_driven3d.md).

## 한국어

- `simcase`: **`em.driven3d`가 기본값 `results.save_fields`로 다시 실행됩니다.** 실행이 각 포트의 색인을 `driven_port`로 넘겼는데 galerkin의 `solve_time_harmonic_electric_field_3d`는 포트의 면 태그(문자열)를 받으므로, 필드를 저장하는(기본값) 모든 문서가 결과 없이 `TypeError`로 멈췄습니다. 이제 각 포트의 태그를 넘깁니다. 산란 행렬과 저장되는 필드는 같은 풀이 호출의 결과입니다. `summary.json`은 다른 종류처럼 저장한 배열의 단위를 `field_units`에 적습니다. 이전에는 어떤 실행도 쓸 수 없던 `electric_field_unit`, `electric_field_line_integral_unit` 대신입니다. [em.driven3d](packages/simcase/em_driven3d.md).
