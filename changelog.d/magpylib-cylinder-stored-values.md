# Added

## English

- Tests: **stored magpylib values for axially magnetised cylinders.** A record in `tests/refsol/reference_values/magpylib/` holds magpylib 6.3.0's closed-form B (T) and H (A/m) for three cylinders (radius 5 mm, half-lengths 1, 5 and 20 mm, B_r = 1.2 T) at points outside, inside, on the axis, very near the axis and near the edge circles, with magpylib's round-off floor. A tracked generator beside it rebuilds the point set and the record from hash-pinned wheels in a separate environment. magpylib is listed as a stored-only reference tool; it is not a dependency. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **축 방향 자화 원기둥의 magpylib 저장값.** `tests/refsol/reference_values/magpylib/`의 레코드에 세 원기둥(반지름 5 mm, 반높이 1·5·20 mm, B_r = 1.2 T)의 바깥·안·축 위·축 아주 가까이·모서리 원 근처 점에서 magpylib 6.3.0의 닫힌 꼴 B(T)와 H(A/m), magpylib 반올림 바닥을 담았습니다. 옆의 추적되는 생성기가 해시 고정 휠로 별도 환경에서 점 집합과 레코드를 다시 만듭니다. magpylib는 저장값 전용 레퍼런스 도구로 목록에 올렸고 의존성이 아닙니다. [저장된 기준값](stored-reference-values.md).
