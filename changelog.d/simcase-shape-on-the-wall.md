# Fixed

## English

- `simcase`: **a flat rect that ends on a wall of the domain is no longer refused for the rounding of `x + w`.** `x: -2.6, w: 4.8` in a domain up to `xmax: 2.2` ends at 2.1999999999999997, and the strip left beside the wall was refused as a "zero-length edge": 17 of 80 random documents with one to six decimals. Coordinates that differ by rounding alone, of a shape and a wall or of two shapes, are now one. Of the shipped examples only `pml_leaky_slab.json` had such a strip; its index moves by 7e-7. [Shape numbers](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **영역의 벽에서 끝나는 평면 직사각형을 `x + w`의 반올림 때문에 거부하지 않습니다.** `xmax: 2.2`인 영역의 `x: -2.6, w: 4.8`은 2.1999999999999997에서 끝나고, 벽 옆에 남은 틈이 "zero-length edge"로 거부되었습니다. 소수 한 자리에서 여섯 자리까지의 무작위 문서 80개 중 17개가 그랬습니다. 이제 도형과 벽, 또는 두 도형의 좌표가 반올림만큼만 다르면 하나로 봅니다. 배포 예제에서는 `pml_leaky_slab.json`에만 그런 틈이 있었고 지수가 7e-7 바뀝니다. [형상 숫자](packages/simcase/document_format.md).
