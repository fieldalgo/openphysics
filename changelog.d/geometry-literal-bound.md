# Fixed

## English

- `simcase`: **a version-1 geometry's bare numbers and expression literals are bounded on their text.** The reader built an exact fraction of a literal before its grid range check, so the time grew with the exponent. `"xmax": 1e4000000` took 1.8 s, and `1e999999999` gave no answer within 20 s on `parse_geometry`, Studio's geometry lab, the 3D check and multiphysics validation. The reader now reads each literal with `physmat.units.exact_number`. A literal whose power of ten is beyond ±1000 is refused with `E-DOMAIN` *<path>: <raw> is far outside the pm grid*, the quantity path's words, in a few milliseconds. Values up to that bound are read and refused by the grid range check as before, and no accepted value changes. [Geometry documents](docs/packages/simcase/geometry_document.md).

## 한국어

- `simcase`: **버전 1 형상의 맨 숫자와 식의 리터럴을 글에서 범위 안으로 읽습니다.** 읽기가 격자 범위 확인 전에 리터럴의 정확한 분수를 만들었으므로, 걸리는 시간이 지수와 함께 늘었습니다. `"xmax": 1e4000000`은 1.8초가 걸렸고, `1e999999999`는 `parse_geometry`, Studio 형상 실험실, 3D 검사, 다중물리 검증에서 20초 안에 답하지 않았습니다. 이제 읽기는 리터럴마다 `physmat.units.exact_number`로 읽습니다. 10의 거듭제곱이 ±1000 밖인 리터럴은 몇 밀리초 안에 물리량 경로와 같은 말 *<path>: <raw> is far outside the pm grid*와 함께 `E-DOMAIN`으로 거부합니다. 그 범위 안의 값은 예전처럼 읽고 격자 범위 확인이 거부하며, 받아들이던 값은 하나도 바뀌지 않습니다. [형상 문서](packages/simcase/geometry_document.md).
