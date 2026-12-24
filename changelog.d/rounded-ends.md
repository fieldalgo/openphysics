# Fixed

## English

- `simcase`: **a flat 2D document with more than six decimals in µm no longer meshes for minutes, or until the point limit, over a strip of 1 pm.** `x` and `w` of a rect were rounded to the 1 pm grid each on its own, so that a rect written up to a wall, or up to its neighbour, could end 1 pm beside it. The far side is rounded once now, also when `w` was computed as `b - a`. Documents whose numbers lie on the grid (six decimals in µm) are the same ([shape numbers](docs/packages/simcase/document_format.md)).

## 한국어

- `simcase`: **µm로 소수 여섯 자리를 넘게 적은 평면 2D 문서가 1 pm 틈을 메시하느라 몇 분씩, 또는 점의 한도까지 걸리지 않습니다.** 직사각형의 `x`와 `w`를 따로 1 pm 격자로 반올림해서, 벽이나 이웃까지로 적은 직사각형이 1 pm 옆에서 끝날 수 있었습니다. 이제 먼 쪽 변을 한 번 반올림하며, `w`를 `b - a`로 계산해 적은 때에도 같습니다. 수가 모두 격자 위에 있는 문서(µm로 소수 여섯 자리)는 그대로입니다([형상 숫자](packages/simcase/document_format.md)).
