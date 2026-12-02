# Fixed

## English

- `gmshio`: **`geo.box_cavity` refuses a box it cannot mesh when it is called.** It used to return a script for `d=0`, `lc=-0.1`, NaN or an infinity, for `True` and for a numeric string, and dropped the imaginary part of a NumPy complex. Each of `a`, `b`, `d` and `lc` must now be a finite positive Python or NumPy integer or float: text raises `TypeError`, everything else out of range `ValueError`, both naming the argument and its range, as in `galerkin.solve_cavity_box`. A valid call writes the same bytes as before; the test pins five such scripts. [gmshio](docs/packages/gmshio/overview.md).

## 한국어

- `gmshio`: **`geo.box_cavity`가 메시를 만들 수 없는 상자를 호출 시점에 거부합니다.** 이전에는 `d=0`, `lc=-0.1`, NaN, 무한대, `True`, 숫자 문자열에도 스크립트를 돌려주었고, NumPy 복소수의 허수부를 버렸습니다. 이제 `a`, `b`, `d`, `lc`는 각각 유한한 양의 Python·NumPy 정수 또는 실수여야 합니다. 문자열은 `TypeError`, 그 밖의 범위 밖 값은 `ValueError`이며 둘 다 인자 이름과 허용 범위를 알려 줍니다. `galerkin.solve_cavity_box`와 같은 규칙입니다. 올바른 호출은 이전과 같은 바이트를 쓰며, 시험이 그런 스크립트 다섯 개를 고정합니다. [gmshio](packages/gmshio/overview.md).
