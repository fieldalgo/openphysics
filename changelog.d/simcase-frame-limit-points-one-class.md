# Changed

## English

- simcase: **large-displacement frames no longer warn falsely where two limit points of one class are placed in a row, and say that a limit point between them is not placed.** Between two maxima placed in a row, W-LIMIT-POINT-CONTRADICTED now bounds the states from above only, and between two minima from below only. A minimum lies between two maxima whether it is placed or not, so a dip there is no contradiction; a state above both maxima still warns. The new info `I-LIMIT-POINT-UNPLACED` names the first such pair and the load factor the unplaced extremum reaches. [Large-displacement frames](docs/packages/simcase/frame_large_displacement3d.md).

## 한국어

- simcase: **큰 변위 골조가 같은 종류의 극한점 둘이 연달아 자리 잡은 곳에서 더는 거짓 경고를 내지 않고, 그 사이의 극한점이 자리 잡지 않았다고 말합니다.** 연달아 자리 잡은 극대 둘 사이에서는 W-LIMIT-POINT-CONTRADICTED가 상태를 위에서만, 극소 둘 사이에서는 아래에서만 막습니다. 극대 둘 사이에는 자리 잡았든 아니든 극소가 있으므로 그곳의 내려감은 어긋남이 아닙니다. 두 극대보다 높은 상태는 여전히 경고합니다. 새 정보 `I-LIMIT-POINT-UNPLACED`가 그런 첫 짝과 자리 잡지 않은 극값이 이르는 하중 계수를 알려 줍니다. [큰 변위 골조](packages/simcase/frame_large_displacement3d.md).
