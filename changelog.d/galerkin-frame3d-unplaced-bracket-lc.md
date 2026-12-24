# Fixed

## English

- galerkin: **the warning for a critical point the bisection cannot place gives its bracket in units of L_c.** It gave the width in the model's length unit while saying "in scaled displacement", so the same frame read 0.000694 in m and 0.694 in mm. It now reads the width over L_c, the mean member length, as the placement tolerance is; `bracket_width` in the record stays a length. The engine page says that past such a point the steps are set by rounding, so the same frame in another length unit can report other states along the same path. [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **이분법이 위치를 정하지 못한 임계점의 경고가 구간을 L_c 단위로 줍니다.** 폭을 "척도 변위로"라고 하면서 모델의 길이 단위로 주었으므로, 같은 골조가 m에서는 0.000694, mm에서는 0.694로 읽혔습니다. 이제 위치 정하기 허용치처럼 폭을 L_c(부재 길이의 평균)로 나눈 값으로 줍니다. 기록의 `bracket_width`는 그대로 길이입니다. 엔진 문서는 그런 점을 지난 뒤의 걸음이 반올림으로 정해지므로, 같은 골조라도 다른 길이 단위에서 같은 경로를 따라 다른 상태를 보고할 수 있다고 말합니다. [3D 골조](packages/galerkin/frame3d.md).
