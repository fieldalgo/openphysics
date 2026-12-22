# Added

## English

- CAD worker: **`tools/studio_cad/build.py --test` builds the worker's Rust unit tests.** The first are those of `repair`'s Q14 decision, run on plain values: a sewn edge or vertex within 4.1 times its gap is excused, one above it is not, nor a widened edge the repair did not sew, an imported body failing the tolerance tests itself, another failing test, a missing gap or a check that could not run.

## 한국어

- CAD 작업기: **`tools/studio_cad/build.py --test`가 작업기의 Rust 단위 시험을 빌드합니다.** 첫 시험은 `repair`의 Q14 판단을 일반 값으로 확인합니다. 틈의 4.1배 이하인 꿰맨 변·꼭짓점은 면제하고, 그보다 넓은 것, repair가 꿰매지 않은 넓어진 변, 가져온 바디가 스스로 공차 시험에 실패하는 경우, 다른 시험의 실패, 틈이 없거나 검사를 할 수 없는 경우는 면제하지 않습니다.
