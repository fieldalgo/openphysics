# Fixed

## English

- `gmshio`, `meshine`: **`box_sides` refuses a box it cannot name, where it is given.** Swapped bounds swapped `left` and `right`; equal bounds named one side and not the other; a NaN bound, a negative `eps` or a NaN `eps` named every side `outer`; and an infinite bound or an `eps` of 1 named every side `left`, all without an error. Both twins now take finite real bounds with `xmin < xmax` and `ymin < ymax` and a finite width, height and diagonal, and an `eps` ≥ 0 for which `eps` times the diagonal is less than half the shorter side, so no point is within the tolerance of two opposite sides. Text raises `TypeError` and everything else out of range `ValueError`, both naming the argument, as in the gmshio geometries. Bounds are compared as Python floats, like the vertices they name, so NumPy float32 bounds no longer round the comparison to float32; every other valid box names its edges as before. [gmshio](docs/packages/gmshio/overview.md), [meshine](docs/packages/meshine/overview.md).

## 한국어

- `gmshio`, `meshine`: **`box_sides`가 이름 붙일 수 없는 상자를 받는 자리에서 거부합니다.** 경계를 뒤바꾸면 `left`와 `right`가 뒤바뀌었고, 같은 경계는 한 변에만 이름을 붙였으며, NaN 경계·음수 `eps`·NaN `eps`는 모든 변을 `outer`로, 무한대 경계나 `eps` 1은 모든 변을 `left`로 만들었습니다. 모두 오류 없이 일어났습니다. 이제 두 쌍둥이 모두 `xmin < xmax`, `ymin < ymax`인 유한한 실수 경계와 유한한 폭·높이·대각선, 그리고 `eps`×대각선이 짧은 변의 절반보다 작은 `eps` ≥ 0을 받습니다. 그래서 어떤 점도 마주 보는 두 변의 허용 오차 안에 함께 들지 않습니다. 문자열은 `TypeError`, 그 밖의 범위 밖 값은 `ValueError`이며 둘 다 인자 이름을 알려 줍니다. gmshio 형상들과 같은 규칙입니다. 경계값은 이름 붙일 꼭짓점과 같이 Python float로 비교하므로, NumPy float32 경계도 더 이상 비교를 float32로 반올림하지 않습니다. 그 밖의 올바른 상자는 전과 같은 이름을 붙입니다. [gmshio](packages/gmshio/overview.md), [meshine](packages/meshine/overview.md).
