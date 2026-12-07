# Fixed

## English

- Docs: **the 1 pm grid section of the geometry page cites physmat, where the code now is.** Its reading and scaling steps cited `packages/simcase/src/simcase/units.py`, which was retired with the format 0.2 internals. They now cite `physmat.units`: a JSON number is read through the shortest repr of its double (`_bare_number`), and every unit of `LENGTH_UNITS`, `in` and `mil` included, is a whole number of pm, so an integer value in the document unit is an integer number of pm. A test checks the cited lines and the units. [Internal grid](docs/packages/simcase/geometry_document.md#internal-grid-1-pm-frozen).

## 한국어

- 문서: **형상 문서의 1 pm 격자 절이 코드가 지금 있는 physmat을 인용합니다.** 읽기와 배율 단계는 format 0.2 내부와 함께 없어진 `packages/simcase/src/simcase/units.py`를 인용했습니다. 이제 `physmat.units`를 인용합니다. JSON 수는 그 double의 가장 짧은 repr로 읽히고(`_bare_number`), `in`과 `mil`을 포함한 `LENGTH_UNITS`의 모든 단위가 pm의 정수배이므로 문서 단위의 정수 값은 정수 pm입니다. 시험이 인용한 줄과 단위들을 확인합니다. [내부 격자](packages/simcase/geometry_document.md#내부-격자-1-pm동결).
