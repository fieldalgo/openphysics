# Fixed

## English

- CAD worker: **a face that a region's construction covers whole (an enclosure made with `subtract`, a cavity) reads an
  exposed area of exactly 0.** Before, its `exposed_area_mm2` was the face table's area less the contacts', two
  integrals of one boundary that differ where a file's vertices lie off their edges' lines (NIST FTC-11, AP242
  edition 2: up to 3 % of a small face, vertices 0.0025 mm off), so a wholly covered face could read as partly exposed
  and take a condition that needs an exposed face. A face that a contact found by imprinting covers keeps the
  difference as before, clipped to 0 below 10⁻⁹ of the face. On 48 public parts in a 5 mm box, 229 of 22,098 faces go
  to 0, 115 of them part faces; nothing else in the replies changes.

## 한국어

- CAD 작업기: **영역의 구성(`subtract`로 만든 둘러싸기, 공동)이 통째로 덮는 면은 노출 넓이가 정확히 0입니다.** 전에는
  `exposed_area_mm2`가 면 표의 넓이에서 접촉의 넓이를 뺀 값이었는데, 이 둘은 같은 경계를 두 방식으로 적분한 것이라
  파일의 꼭짓점이 모서리 선에서 벗어난 곳(NIST FTC-11, AP242 2판: 꼭짓점 0.0025 mm, 작은 면의 최대 3 %)에서
  달랐습니다. 그래서 다 덮인 면이 일부 드러난 것처럼 읽혀, 드러난 면이 있어야 하는 조건을 받을 수 있었습니다.
  각인으로 찾은 접촉이 덮는 면은 전처럼 그 차이를 두고, 면의 10⁻⁹ 밑이면 0으로 자릅니다. 공개 부품 48개를 5 mm
  상자에 넣으면 22,098면 가운데 229면(부품 면 115)이 0이 되고, 회신의 다른 것은 바뀌지 않습니다.
